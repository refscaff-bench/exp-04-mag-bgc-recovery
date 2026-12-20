#!/usr/bin/env python3
import csv
import gzip
import re
import shutil
from collections import defaultdict
from pathlib import Path

BASE = Path("data/raw")
ALL_ORG_TSV = Path("results/01_triplet_selection/cami2_all_organisms.tsv")
OUT_RESULTS = Path("results/01_triplet_selection")
OUT_TRIPLETS = Path("data/triplets")

DATASETS = {
    "marine": {
        "ref_dir": BASE / "references/marine_ref",
        "mh_fasta": BASE / "megahit_assemblies/marine_ma/marmgCAMI2_short_read_pooled_megahit_assembly_f1k_clean.fasta",
        "mh_bin": BASE / "metadata/binning/genome_binning/marine_dataset/data/ground_truth/marine_megahit.binning",
        "gsa_fasta": BASE / "gsa_assemblies/marine_gsa/anonymous_gsa_pooled.fasta.gz",
        "gsa_bin": BASE / "metadata/binning/genome_binning/marine_dataset/data/ground_truth/gsa_pooled_mapping_short.binning",
        "otu_map": BASE / "gsa_assemblies/marine_gsa/genome_to_id.tsv",
    },
    "plant_associated": {
        "ref_dir": BASE / "references/plant_associated_ref",
        "mh_fasta": BASE / "megahit_assemblies/plant_associated_ma/rhimgCAMI2_short_read_pooled_megahit_f1k.clean.fasta",
        "mh_bin": BASE / "metadata/binning/genome_binning/plant_associated_dataset/data/ground_truth/rhizosphere_megahit.binning",
        "gsa_fasta": BASE / "gsa_assemblies/plant_associated_gsa/anonymous_gsa_pooled.fasta.gz",
        "gsa_bin": BASE / "metadata/binning/genome_binning/plant_associated_dataset/data/ground_truth/rhizosphere_short_read_pooled_gsa.binning",
        "otu_map": BASE / "gsa_assemblies/plant_associated_gsa/genome_to_id.tsv",
    },
}


def norm(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", name)


def safe_name(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name)


def build_seq_to_targets(bin_path: Path, selected: set, norm_map: dict, otu_map: dict):
    seq_to_bins = defaultdict(set)
    si, bi = 0, 1
    with bin_path.open() as fh:
        for line in fh:
            if line.startswith("@@"):
                cols = line.lstrip("@").strip().split("\t")
                si, bi = cols.index("SEQUENCEID"), cols.index("BINID")
                continue
            if not line.strip() or line.startswith("@"):
                continue
            parts = line.rstrip("\n").split("\t")
            seq_id, raw_bin = parts[si], parts[bi]
            target = otu_map.get(raw_bin, raw_bin)
            if target not in selected:
                target = norm_map.get(norm(target))
            if target in selected:
                seq_to_bins[seq_id].add(target)
    return seq_to_bins


def stream_extract(fasta_path: Path, seq_to_bins: dict, out_dir: Path, suffix: str, safe_ids: dict):
    out_dir.mkdir(parents=True, exist_ok=True)
    handles = {}
    stats = {b: [0, 0] for b in safe_ids}

    opener = gzip.open if fasta_path.suffix == ".gz" else open
    mode = "rt"

    try:
        for b, sid in safe_ids.items():
            handles[b] = (out_dir / f"{sid}{suffix}").open("w")

        active_bins = ()
        with opener(fasta_path, mode) as fh:
            for line in fh:
                if line.startswith(">"):
                    cid = line[1:].split()[0]
                    active_bins = tuple(seq_to_bins.get(cid, ()))
                    if active_bins:
                        for b in active_bins:
                            handles[b].write(line)
                            stats[b][0] += 1
                elif active_bins:
                    seq_len = len(line.strip())
                    for b in active_bins:
                        handles[b].write(line)
                        stats[b][1] += seq_len
    finally:
        for fh in handles.values():
            fh.close()

    return stats


def main():
    all_rows = list(csv.DictReader(ALL_ORG_TSV.open(), delimiter="\t"))

    # Dataset filtering summary
    summary = []
    for ds in ("marine", "plant_associated", "strain_madness"):
        sub = [r for r in all_rows if r["dataset"] == ds]
        summary.append({
            "dataset": ds,
            "total_refs": len(sub),
            "gt_lt5": sum(int(r["gt_contigs"]) < 5 for r in sub),
            "megahit_gt100": sum(int(r["megahit_contigs"]) > 100 for r in sub),
            "gt_lt5_and_mh_gt100": sum(int(r["gt_contigs"]) < 5 and int(r["megahit_contigs"]) > 100 for r in sub),
            "triplets_gsa_lt5": sum(int(r["pass_triplet_gsa_all"]) == 1 for r in sub),
        })

    summary_tsv = OUT_RESULTS / "dataset_summary.tsv"
    with summary_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(summary)

    # Extract triplets per dataset
    triplet_rows = []
    renamed = []

    for ds, cfg in DATASETS.items():
        winners = [r for r in all_rows if r["dataset"] == ds and int(r["pass_triplet_gsa_all"]) == 1]
        selected = {r["bin_id"] for r in winners}
        norm_map = {norm(b): b for b in selected}
        safe_ids = {b: safe_name(b) for b in sorted(selected)}

        for b, sid in safe_ids.items():
            if b != sid:
                renamed.append((ds, b, sid))

        # Copy ground-truth references
        gt_out = OUT_TRIPLETS / ds / "ground_truth"
        gt_out.mkdir(parents=True, exist_ok=True)
        for b, sid in safe_ids.items():
            shutil.copy2(cfg["ref_dir"] / f"{b}.fasta", gt_out / f"{sid}.fasta")

        # Load OTU map for GSA
        otu_map = {}
        with cfg["otu_map"].open() as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                stem = Path(parts[1]).stem
                target = stem if stem in selected else norm_map.get(norm(stem))
                if target in selected:
                    otu_map[parts[0]] = target

        # Extract MEGAHIT and GSA FASTAs
        mh_map = build_seq_to_targets(cfg["mh_bin"], selected, norm_map, {})
        gsa_map = build_seq_to_targets(cfg["gsa_bin"], selected, norm_map, otu_map)

        mh_stats = stream_extract(cfg["mh_fasta"], mh_map, OUT_TRIPLETS / ds / "megahit", "_megahit.fasta", safe_ids)
        gsa_stats = stream_extract(cfg["gsa_fasta"], gsa_map, OUT_TRIPLETS / ds / "gsa", "_gsa.fasta", safe_ids)

        # Verify counts match metadata
        for r in sorted(winners, key=lambda x: x["bin_id"]):
            b = r["bin_id"]
            mh_c, mh_bp = mh_stats[b]
            gsa_c, gsa_bp = gsa_stats[b]
            gt_c, gt_bp = int(r["gt_contigs"]), int(r["gt_bp"])

            assert mh_c == int(r["megahit_contigs"]), f"MH mismatch {b}: {mh_c} != {r['megahit_contigs']}"
            assert gsa_c == int(r["gsa_contigs_all"]), f"GSA mismatch {b}: {gsa_c} != {r['gsa_contigs_all']}"

            triplet_rows.append({
                "dataset": ds,
                "organism_id": safe_ids[b],
                "ref_stem": b,
                "gt_contigs": gt_c,
                "gt_bp": gt_bp,
                "gsa_contigs": gsa_c,
                "gsa_bp": gsa_bp,
                "megahit_contigs": mh_c,
                "megahit_bp": mh_bp,
                "gsa_len_ratio": f"{gsa_bp / gt_bp:.4f}",
                "megahit_len_ratio": f"{mh_bp / gt_bp:.4f}",
            })

        print(f"[{ds}] extracted and verified {len(winners)} triplets")

    triplets_tsv = OUT_RESULTS / "selected_triplets.tsv"
    with triplets_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(triplet_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(triplet_rows)

    print(f"Saved: {summary_tsv}")
    print(f"Saved: {triplets_tsv} ({len(triplet_rows)} triplets)")
    if renamed:
        print("Sanitized filenames:")
        for ds, old, new in renamed:
            print(f"  {ds}: {old} -> {new}")


if __name__ == "__main__":
    main()
