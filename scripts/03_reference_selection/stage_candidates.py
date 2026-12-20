#!/usr/bin/env python3
"""Offline metadata-first NCBI reference screening for Chapter 3 (sorted by LostF1)."""

import argparse
import csv
import datetime
import json
import logging
import re
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path

import yaml

ABOVE_GENUS_RANKS = {
    "family", "order", "class", "phylum", "kingdom", "domain", "superkingdom", "realm"
}


def norm(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", name)


def setup_logger(log_path: Path) -> logging.Logger:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("stage_candidates")
    logger.setLevel(logging.DEBUG)
    logger.handlers.clear()

    fh = logging.FileHandler(log_path, mode="w")
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(logging.Formatter("%(asctime)s [%(levelname)-7s] %(message)s", "%Y-%m-%d %H:%M:%S"))
    logger.addHandler(fh)

    ch = logging.StreamHandler()
    ch.setLevel(logging.INFO)
    ch.setFormatter(logging.Formatter("[%(levelname)s] %(message)s"))
    logger.addHandler(ch)
    return logger


def load_cami2_taxids(cami_cfg: dict, logger: logging.Logger) -> dict[tuple[str, str], tuple[int, str, str]]:
    """Returns (dataset, norm_stem) -> (ncbi_taxid, genome_id, novelty_category)."""
    mapping = {}
    for ds, paths in cami_cfg.items():
        gid_to_meta = {}
        with Path(paths["metadata"]).open() as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                gid_to_meta[row["genome_ID"].strip()] = (
                    int(row["NCBI_ID"].strip()),
                    row.get("novelty_category", "").strip(),
                )
        with Path(paths["genome_to_id"]).open() as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                gid, fpath = parts[0].strip(), parts[1].strip()
                if gid in gid_to_meta:
                    tid, nov = gid_to_meta[gid]
                    mapping[(ds, norm(Path(fpath).stem))] = (tid, gid, nov)
    logger.info(f"Loaded {len(mapping):,} offline CAMI2 genome->TaxID mappings")
    return mapping


def load_taxonomy(tax_dir: Path, logger: logging.Logger):
    parent_map: dict[int, int] = {}
    rank_map: dict[int, str] = {}
    children_map: dict[int, list[int]] = defaultdict(list)
    merged_map: dict[int, int] = {}

    with (tax_dir / "nodes.dmp").open() as fh:
        for line in fh:
            parts = [p.strip() for p in line.split("|")]
            tid, pid, rank = int(parts[0]), int(parts[1]), parts[2].lower()
            parent_map[tid] = pid
            rank_map[tid] = rank
            if tid != pid:
                children_map[pid].append(tid)

    merged_path = tax_dir / "merged.dmp"
    if merged_path.is_file():
        with merged_path.open() as fh:
            for line in fh:
                parts = [p.strip() for p in line.split("|")]
                merged_map[int(parts[0])] = int(parts[1])

    logger.info(f"Loaded taxonomy: {len(parent_map):,} nodes, {len(merged_map):,} merged TaxIDs")
    return parent_map, rank_map, children_map, merged_map


def load_hq_assemblies(summary_path: Path, cfg_filter: dict, merged_map: dict[int, int], logger: logging.Logger):
    allowed_levels = set(cfg_filter["assembly_levels"])
    req_status = cfg_filter["version_status"]
    max_contigs = int(cfg_filter["max_contig_count"])

    by_taxid: dict[int, list[tuple[str, str]]] = defaultdict(list)
    total_rows = hq_rows = 0

    with summary_path.open() as fh:
        header = None
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                header = line.lstrip("#").rstrip("\n").split("\t")
                break
        if not header:
            raise RuntimeError(f"Header not found in {summary_path}")

        i_acc = header.index("assembly_accession")
        i_bp = header.index("bioproject")
        i_tid = header.index("taxid")
        i_stid = header.index("species_taxid")
        i_ver = header.index("version_status")
        i_lvl = header.index("assembly_level")
        i_ctg = header.index("contig_count")

        for line in fh:
            total_rows += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= i_ctg:
                continue
            if parts[i_ver] != req_status or parts[i_lvl] not in allowed_levels:
                continue
            ctg_raw = parts[i_ctg]
            if not ctg_raw.isdigit() or int(ctg_raw) > max_contigs:
                continue

            hq_rows += 1
            acc, bp = parts[i_acc], parts[i_bp]
            tids = set()
            for raw_t in (parts[i_tid], parts[i_stid]):
                if raw_t.isdigit():
                    t = int(raw_t)
                    tids.add(merged_map.get(t, t))
            for t in tids:
                by_taxid[t].append((acc, bp))

    logger.info(f"Streamed {total_rows:,} GenBank records -> {hq_rows:,} HQ assemblies ({sorted(allowed_levels)}, contigs <= {max_contigs})")
    return by_taxid, total_rows, hq_rows


def collect_descendants(
    root_tid: int,
    children_map: dict[int, list[int]],
    by_taxid: dict[int, list[tuple[str, str]]],
    exclude_bp: str | None,
) -> tuple[list[str], int]:
    stack = [root_tid]
    seen = {root_tid}
    accs: set[str] = set()
    excl: set[str] = set()
    while stack:
        node = stack.pop()
        for acc, bp in by_taxid.get(node, ()):
            if exclude_bp and bp == exclude_bp:
                excl.add(acc)
            else:
                accs.add(acc)
        for ch in children_map.get(node, ()):
            if ch not in seen:
                seen.add(ch)
                stack.append(ch)
    return sorted(accs), len(excl)


def cmd_version(cmd: list[str]) -> str:
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, check=False)
        txt = (out.stdout or out.stderr).strip().splitlines()
        return txt[0] if txt else "unknown"
    except Exception:
        return "unavailable"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config/03_refs.yaml")
    args = parser.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text())
    out_results = Path(cfg["outputs"]["results_dir"])
    out_staging = Path(cfg["outputs"]["staging_dir"])
    out_logs = Path(cfg["outputs"]["logs_dir"])
    out_results.mkdir(parents=True, exist_ok=True)
    if out_staging.exists():
        shutil.rmtree(out_staging)
    out_staging.mkdir(parents=True, exist_ok=True)

    logger = setup_logger(out_logs / "stage_candidates.log")
    logger.info("Starting offline Chapter 3 metadata-first screening (sorted by LostF1)")

    # Load selected_triplets for original ref_stem mapping
    ref_stems = {
        (r["dataset"], r["organism_id"]): r["ref_stem"]
        for r in csv.DictReader(Path(cfg["inputs"]["selected_triplets_tsv"]).open(), delimiter="\t")
    }

    triplets = list(csv.DictReader(Path(cfg["inputs"]["baseline_tsv"]).open(), delimiter="\t"))
    triplets.sort(
        key=lambda r: (
            int(r["lost_full_single"]),
            int(r["lost_to_missed"]),
            int(r["gt_bgcs"]),
            r["organism_id"],
        ),
        reverse=True,
    )

    cami_taxids = load_cami2_taxids(cfg["inputs"]["cami2_metadata"], logger)
    parent_map, rank_map, children_map, merged_map = load_taxonomy(Path(cfg["inputs"]["taxonomy_dir"]), logger)
    summary_path = Path(cfg["inputs"]["assembly_summary"])
    by_taxid, total_gb, hq_gb = load_hq_assemblies(summary_path, cfg["filtering"], merged_map, logger)

    min_refs = int(cfg["filtering"]["min_refs"])
    early_stop = int(cfg["filtering"]["species_early_stop"])

    rows = []
    for rank_idx, t in enumerate(triplets, 1):
        ds = t["dataset"]
        oid = t["organism_id"]
        rstem = ref_stems[(ds, oid)]
        bp_match = re.search(r"(PRJ[A-Z]{2}\d+)", oid)
        query_bp = bp_match.group(1) if bp_match else ""

        hit = cami_taxids.get((ds, norm(rstem))) or cami_taxids.get((ds, norm(oid)))
        if hit is None:
            raise RuntimeError(f"Failed to resolve offline CAMI2 TaxID for {ds}/{oid} (ref_stem={rstem})")

        raw_tid, cami_gid, novelty = hit
        init_tid = merged_map.get(raw_tid, raw_tid)
        init_rank = rank_map.get(init_tid, "unknown")

        # Build upward lineage stopping cleanly at genus (never crossing into family+)
        lineage = []
        cur = init_tid
        visited = set()
        while cur and cur != 1 and cur not in visited:
            visited.add(cur)
            r = rank_map.get(cur, "unknown")
            if r in ABOVE_GENUS_RANKS:
                break
            lineage.append((cur, r))
            if r == "genus":
                break
            nxt = parent_map.get(cur)
            if nxt is None or nxt == cur:
                break
            cur = nxt

        if not lineage:
            lineage = [(init_tid, init_rank)]

        # Identify species index (if present) and genus/top-valid node
        sp_idx = next((i for i, (_, r) in enumerate(lineage) if r == "species"), None)
        sp_tid = lineage[sp_idx][0] if sp_idx is not None else None
        sp_accs, _ = collect_descendants(sp_tid, children_map, by_taxid, query_bp or None) if sp_tid else ([], 0)

        gn_tid, gn_rank = lineage[-1]
        gn_accs, gn_excl = collect_descendants(gn_tid, children_map, by_taxid, query_bp or None)

        # Climb node-by-node from species (if present) up to genus; stop at first node >= early_stop (30)
        start_idx = sp_idx if sp_idx is not None else len(lineage) - 1
        sel_tid, sel_rank, sel_accs, sel_excl = gn_tid, gn_rank, gn_accs, gn_excl
        if sp_tid is not None and len(sp_accs) >= early_stop:
            sp_accs_full, sp_excl = collect_descendants(sp_tid, children_map, by_taxid, query_bp or None)
            sel_tid, sel_rank, sel_accs, sel_excl = sp_tid, "species", sp_accs_full, sp_excl

        if len(sel_accs) >= min_refs:
            status = "STAGED"
            acc_file = out_staging / oid / "accessions.txt"
            acc_file.parent.mkdir(parents=True, exist_ok=True)
            acc_file.write_text("\n".join(sel_accs) + "\n")
            acc_file_str = str(acc_file)
        else:
            status = "INSUFFICIENT_METADATA"
            acc_file_str = ""

        rows.append({
            "lostf1_rank": rank_idx, "dataset": ds, "organism_id": oid,
            "lost_f1": int(t["lost_full_single"]), "gt_bgcs": int(t["gt_bgcs"]),
            "gsa_f1": int(t["gsa_full_single"]), "mh_f1": int(t["mh_full_single"]),
            "mh_gf_pct": t["megahit_gf_pct"], "mh_contigs": int(t["megahit_contigs"]),
            "cami_genome_id": cami_gid, "cami_novelty": novelty, "query_bioproject": query_bp,
            "raw_taxid": raw_tid, "resolved_taxid": init_tid, "initial_rank": init_rank,
            "species_taxid": sp_tid or "", "species_candidates": len(sp_accs),
            "genus_taxid": gn_tid, "genus_candidates": len(gn_accs),
            "selected_rank": sel_rank, "selected_taxid": sel_tid, "selected_candidates": len(sel_accs),
            "excluded_self_bp": sel_excl, "stage_status": status, "staged_accessions_file": acc_file_str,
        })

    out_tsv = out_results / "staging_summary.tsv"
    with out_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    # Write provenance record for Zenodo / reproducibility
    prov = {
        "generated_at": datetime.datetime.now().isoformat(),
        "config": cfg["filtering"],
        "assembly_summary": {
            "path": str(summary_path),
            "size_bytes": summary_path.stat().st_size,
            "mtime": datetime.datetime.fromtimestamp(summary_path.stat().st_mtime).isoformat(),
            "total_records": total_gb,
            "hq_filtered_records": hq_gb,
        },
        "taxonomy_nodes_mtime": datetime.datetime.fromtimestamp(
            (Path(cfg["inputs"]["taxonomy_dir"]) / "nodes.dmp").stat().st_mtime
        ).isoformat(),
        "tool_versions": {
            "datasets": cmd_version(["datasets", "--version"]),
            "skani": cmd_version(["skani", "--version"]),
            "nucmer": cmd_version(["nucmer", "--version"]),
            "snakemake": cmd_version(["snakemake", "--version"]),
        },
        "counts": {
            "total_triplets": len(rows),
            "staged": sum(r["stage_status"] == "STAGED" for r in rows),
            "insufficient_metadata": sum(r["stage_status"] == "INSUFFICIENT_METADATA" for r in rows),
        },
    }
    (out_results / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")

    logger.info(f"Done: STAGED={prov['counts']['staged']} | INSUFFICIENT_METADATA={prov['counts']['insufficient_metadata']} | UNRESOLVED=0 / {len(rows)}")
    logger.info(f"Saved: {out_tsv} and {out_results / 'provenance.json'}")

    print("\n=== TOP 30 ORGANISMS BY LostF1 (OFFLINE METADATA SCREEN) ===")
    hdr = f"{'Rk':>2} {'Ds':<5} {'Organism':<44} {'LostF1':>6} {'MH_GF':>6} {'SpCnt':>6} {'GnCnt':>6} {'SelRk':<13} {'SelCnt':>6} {'Status'}"
    print(hdr)
    print("-" * len(hdr))
    for r in rows[:30]:
        ds_short = "plant" if r["dataset"] == "plant_associated" else "mar"
        print(
            f"{r['lostf1_rank']:>2} {ds_short:<5} {r['organism_id'][:43]:<44} {r['lost_f1']:>6} "
            f"{float(r['mh_gf_pct']):>5.1f}% {r['species_candidates']:>6} {r['genus_candidates']:>6} "
            f"{str(r['selected_rank'])[:13]:<13} {r['selected_candidates']:>6} {r['stage_status']}"
        )


if __name__ == "__main__":
    main()
