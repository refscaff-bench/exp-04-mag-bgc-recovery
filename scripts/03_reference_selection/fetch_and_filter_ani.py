#!/usr/bin/env python3
"""Download NCBI candidate genomes, filter by [90%, 99%] ANI, and export clean top-K panel."""

import argparse
import concurrent.futures
import csv
import datetime
import json
import logging
import random
import shutil
import subprocess
import sys
import time
from pathlib import Path

import yaml


def setup_logger(log_path: Path) -> logging.Logger:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("fetch_ani")
    logger.setLevel(logging.DEBUG)
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s [%(levelname)-7s] %(message)s", "%Y-%m-%d %H:%M:%S")
    fh = logging.FileHandler(log_path, mode="w")
    fh.setFormatter(fmt)
    ch = logging.StreamHandler(sys.stdout)
    ch.setFormatter(fmt)
    logger.addHandler(fh)
    logger.addHandler(ch)
    return logger


def run_with_retry(cmd: list[str], logger: logging.Logger, retries: int = 5, wait_base: int = 5) -> None:
    for attempt in range(retries):
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode == 0:
            return
        err = (res.stderr or res.stdout or "").strip()[:400]
        logger.warning(f"Attempt {attempt + 1}/{retries} failed ({cmd[0]} {cmd[1]}): {err}")
        if attempt < retries - 1:
            sleep_s = wait_base * (2 ** attempt) + random.uniform(1.0, 4.0)
            time.sleep(sleep_s)
        else:
            raise RuntimeError(f"Command failed after {retries} attempts: {' '.join(cmd)}")


def fasta_length(path: Path) -> int:
    total = 0
    with path.open() as fh:
        for line in fh:
            if not line.startswith(">"):
                total += len(line.strip())
    return total


def run_anim_pair(query_fa: Path, ref_fa: Path, prefix: Path) -> tuple[float, float]:
    q_len = fasta_length(query_fa)
    if q_len == 0:
        return 0.0, 0.0
    try:
        subprocess.run(
            ["nucmer", "-l", "14", "--mum", "-p", str(prefix), str(ref_fa), str(query_fa)],
            check=True, capture_output=True, text=True,
        )
        filt_delta = Path(f"{prefix}.filter.delta")
        with filt_delta.open("w") as out_fh:
            subprocess.run(["delta-filter", "-1", f"{prefix}.delta"], stdout=out_fh, check=True)
        coords = subprocess.run(
            ["show-coords", "-H", "-T", "-r", "-c", "-l", str(filt_delta)],
            capture_output=True, text=True, check=True,
        ).stdout
        mapped = weighted = 0.0
        for line in coords.splitlines():
            if not line.strip():
                continue
            parts = line.split("\t")
            ln2, idy = float(parts[5]), float(parts[6])
            mapped += ln2
            weighted += ln2 * idy
        if mapped == 0.0:
            return 0.0, 0.0
        return weighted / mapped, (mapped / q_len) * 100.0
    except Exception:
        return 0.0, 0.0


def parse_skani(tsv_path: Path, gt_fa: Path, mh_fa: Path) -> dict[str, dict]:
    gt_res = str(gt_fa.resolve())
    mh_res = str(mh_fa.resolve())
    records: dict[str, dict] = {}
    if not tsv_path.is_file():
        return records

    with tsv_path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            ref_path = row["Ref_file"].strip()
            q_path = str(Path(row["Query_file"].strip()).resolve())
            ani = float(row["ANI"])
            af = float(row["Align_fraction_query"])
            rec = records.setdefault(ref_path, {
                "ref_path": ref_path,
                "accession": Path(ref_path).parent.name,
                "ref_file": Path(ref_path).name,
                "gt_ani": 0.0, "gt_af": 0.0,
                "draft_ani": 0.0, "draft_af": 0.0,
            })
            if q_path == gt_res:
                rec["gt_ani"], rec["gt_af"] = ani, af
            elif q_path == mh_res:
                rec["draft_ani"], rec["draft_af"] = ani, af
    return records


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--organism", required=True)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--gt-fasta", required=True)
    parser.add_argument("--megahit-fasta", required=True)
    parser.add_argument("--accessions", required=True)
    parser.add_argument("--status-json", required=True)
    parser.add_argument("--panel-dir", required=True)
    parser.add_argument("--meta-dir", required=True)
    parser.add_argument("--work-dir", required=True)
    parser.add_argument("--log", required=True)
    parser.add_argument("--config", default="config/03_refs.yaml")
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text())["filtering"]
    ani_min = float(cfg["ani_min"])
    ani_max = float(cfg["ani_max"])
    top_k = int(cfg["top_k"])
    min_refs = int(cfg["min_refs"])
    mummer_pre = float(cfg["mummer_prefilter_ani"])
    mummer_all_le = int(cfg["mummer_always_if_le"])

    gt_fa = Path(args.gt_fasta).resolve()
    mh_fa = Path(args.megahit_fasta).resolve()
    acc_file = Path(args.accessions).resolve()
    status_path = Path(args.status_json)
    panel_dir = Path(args.panel_dir)
    meta_dir = Path(args.meta_dir)
    work_dir = Path(args.work_dir)
    logger = setup_logger(Path(args.log))

    meta_dir.mkdir(parents=True, exist_ok=True)
    status_path.parent.mkdir(parents=True, exist_ok=True)

    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    try:
        n_acc = sum(1 for l in acc_file.open() if l.strip())
        logger.info(f"[{args.organism}] Starting download for {n_acc} candidate accessions")

        zip_path = work_dir / "genomes.zip"
        run_with_retry([
            "datasets", "download", "genome", "accession",
            "--inputfile", str(acc_file),
            "--filename", str(zip_path),
            "--dehydrated", "--include", "genome",
        ], logger)

        subprocess.run(["unzip", "-q", "-o", str(zip_path), "-d", str(work_dir)], check=True)
        run_with_retry(["datasets", "rehydrate", "--directory", str(work_dir)], logger)

        ref_fastas = sorted((work_dir / "ncbi_dataset" / "data").glob("*/*.fna"))
        logger.info(f"[{args.organism}] Rehydrated {len(ref_fastas)} candidate FASTAs")

        qlist = work_dir / "queries.txt"
        rlist = work_dir / "refs.txt"
        qlist.write_text(f"{gt_fa}\n{mh_fa}\n")
        rlist.write_text("\n".join(str(p.resolve()) for p in ref_fastas) + "\n")

        # 1. Fast skani pass
        skani_out = work_dir / "skani.tsv"
        subprocess.run(
            ["skani", "dist", "--ql", str(qlist), "--rl", str(rlist), "-o", str(skani_out), "-t", str(args.threads)],
            check=True, capture_output=True, text=True,
        )
        skani_recs = parse_skani(skani_out, gt_fa, mh_fa)
        rows = list(skani_recs.values())
        tool_used = "skani"

        def select_in_band(rec_list: list[dict]) -> list[dict]:
            hits = [r for r in rec_list if ani_min <= r["gt_ani"] <= ani_max]
            hits.sort(key=lambda r: (r["gt_ani"], r["gt_af"], r["draft_ani"]), reverse=True)
            return hits

        in_band = select_in_band(rows)
        logger.info(f"[{args.organism}] skani found {len(in_band)} hits in [{ani_min}%, {ani_max}%]")

        # 2. Targeted MUMmer fallback only if skani found < top_k
        if len(in_band) < top_k and ref_fastas:
            if len(ref_fastas) <= mummer_all_le:
                verify_paths = [p.resolve() for p in ref_fastas]
            else:
                verify_paths = [
                    Path(r["ref_path"]).resolve()
                    for r in rows
                    if r["gt_ani"] >= mummer_pre
                ]

            if verify_paths:
                logger.info(
                    f"[{args.organism}] Running MUMmer ANIm fallback on {len(verify_paths)}/{len(ref_fastas)} "
                    f"candidates (prefilter >= {mummer_pre}% or pool <= {mummer_all_le})"
                )
                tool_used = "ANIm_MUMmer"
                mummer_dir = work_dir / "mummer"
                mummer_dir.mkdir(exist_ok=True)

                def eval_one(rp: Path) -> dict:
                    acc = rp.parent.name
                    g_ani, g_af = run_anim_pair(gt_fa, rp, mummer_dir / f"gt_{acc}")
                    d_ani, d_af = run_anim_pair(mh_fa, rp, mummer_dir / f"mh_{acc}")
                    return {
                        "ref_path": str(rp),
                        "accession": acc,
                        "ref_file": rp.name,
                        "gt_ani": g_ani, "gt_af": g_af,
                        "draft_ani": d_ani, "draft_af": d_af,
                    }

                m_rows = []
                with concurrent.futures.ThreadPoolExecutor(max_workers=args.threads) as ex:
                    for res in ex.map(eval_one, verify_paths):
                        m_rows.append(res)
                rows = m_rows
                in_band = select_in_band(rows)
                logger.info(f"[{args.organism}] MUMmer ANIm found {len(in_band)} hits in [{ani_min}%, {ani_max}%]")
            else:
                logger.info(f"[{args.organism}] Skipping MUMmer fallback: 0 candidates >= {mummer_pre}% ANI in skani")

        excluded_gt_max = sum(r["gt_ani"] > ani_max for r in rows)
        rows.sort(key=lambda r: (r["gt_ani"], r["gt_af"], r["draft_ani"]), reverse=True)

        # Save all scored candidates
        cols = ["accession", "ref_file", "gt_ani", "draft_ani", "gt_af", "draft_af"]
        with (meta_dir / "ani_all_candidates.tsv").open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            for r in rows:
                w.writerow({k: (f"{r[k]:.4f}" if isinstance(r[k], float) else r[k]) for k in cols})

        # Export panel if >= min_refs
        if len(in_band) >= min_refs:
            selected = in_band[:top_k]
            if panel_dir.exists():
                shutil.rmtree(panel_dir)
            panel_dir.mkdir(parents=True, exist_ok=True)

            with (meta_dir / f"ani_selected_top{top_k}.tsv").open("w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
                w.writeheader()
                for r in selected:
                    w.writerow({k: (f"{r[k]:.4f}" if isinstance(r[k], float) else r[k]) for k in cols})
                    src = Path(r["ref_path"])
                    shutil.copy2(src, panel_dir / f"{r['accession']}.fna")

            status = {
                "organism_id": args.organism,
                "dataset": args.dataset,
                "ani_status": "COMPLETED",
                "tool_used": tool_used,
                "requested_accessions": n_acc,
                "downloaded_candidates": len(ref_fastas),
                "excluded_ani_gt_max": excluded_gt_max,
                "in_band_count": len(in_band),
                "selected_ref_count": len(selected),
                "min_gt_ani": round(min(r["gt_ani"] for r in selected), 4),
                "max_gt_ani": round(max(r["gt_ani"] for r in selected), 4),
                "median_draft_ani": round(sorted(r["draft_ani"] for r in selected)[len(selected) // 2], 4),
                "panel_dir": str(panel_dir),
                "runtime_sec": round(time.time() - t0, 1),
                "finished_at": datetime.datetime.now().isoformat(),
            }
            logger.info(
                f"[{args.organism}] COMPLETED: exported {len(selected)} refs "
                f"(GT ANI {status['min_gt_ani']}-{status['max_gt_ani']}%, "
                f"excluded >{ani_max}%: {excluded_gt_max}) in {status['runtime_sec']}s"
            )
        else:
            if panel_dir.exists():
                shutil.rmtree(panel_dir)
            status = {
                "organism_id": args.organism,
                "dataset": args.dataset,
                "ani_status": "INSUFFICIENT_ANI_REFS",
                "tool_used": tool_used,
                "requested_accessions": n_acc,
                "downloaded_candidates": len(ref_fastas),
                "excluded_ani_gt_max": excluded_gt_max,
                "in_band_count": len(in_band),
                "selected_ref_count": 0,
                "min_gt_ani": None,
                "max_gt_ani": None,
                "median_draft_ani": None,
                "panel_dir": "",
                "runtime_sec": round(time.time() - t0, 1),
                "finished_at": datetime.datetime.now().isoformat(),
            }
            logger.info(
                f"[{args.organism}] INSUFFICIENT_ANI_REFS: {len(in_band)}/{min_refs} in [{ani_min}%, {ani_max}%] "
                f"(excluded >{ani_max}%: {excluded_gt_max}) in {status['runtime_sec']}s"
            )

        status_path.write_text(json.dumps(status, indent=2) + "\n")
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
