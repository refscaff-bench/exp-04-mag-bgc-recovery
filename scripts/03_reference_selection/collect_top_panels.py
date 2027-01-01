#!/usr/bin/env python3
"""Walk LostF1-ranked STAGED organisms via Snakemake (exhaustive by default)."""

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

import yaml


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="config/03_refs.yaml")
    parser.add_argument("--cores", type=int, default=8)
    parser.add_argument(
        "--stop-at-target",
        action="store_true",
        default=False,
        help="Stop once target_cohort_size panels complete (legacy capped mode).",
    )
    args = parser.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text())
    results_dir = Path(cfg["outputs"]["results_dir"])
    target_n = int(cfg["filtering"]["target_cohort_size"])
    exhaustive = bool(cfg["filtering"].get("exhaustive_screening", True)) and not args.stop_at_target

    rows = list(csv.DictReader((results_dir / "staging_summary.tsv").open(), delimiter="\t"))
    staged = [r for r in rows if r["stage_status"] == "STAGED"]

    evaluated = []
    completed = []

    for r in staged:
        oid = r["organism_id"]
        rank = int(r["lostf1_rank"])
        cand = int(r["selected_candidates"])
        status_json = results_dir / "status" / f"{oid}.json"

        label = f"{len(completed)} eligible / {len(evaluated)}/{len(staged)} staged"
        print(f"\n>>> [{label}] Evaluating Rank {rank}: {oid} ({cand} candidates)", flush=True)

        if not status_json.is_file():
            cmd = [
                "snakemake", "-s", "workflow/03_download_refs.smk",
                str(status_json),
                "--cores", str(args.cores),
                "--resources", "ncbi_dl=1",
                "--config", f"organisms={oid}",
            ]
            rc = subprocess.run(cmd).returncode
            if rc != 0:
                print(f"[ERROR] Snakemake failed for {oid} (rc={rc})", file=sys.stderr)
                sys.exit(rc)

        d = json.loads(status_json.read_text())
        evaluated.append(oid)
        if d.get("ani_status") == "COMPLETED":
            completed.append(oid)
            print(
                f"    PASS ({len(completed)} eligible): {oid} | "
                f"ANI {d['min_gt_ani']}-{d['max_gt_ani']}% | refs={d['selected_ref_count']}",
                flush=True,
            )
        else:
            print(
                f"    SKIP: {oid} -> {d.get('ani_status')} "
                f"(in [90%,99%]: {d.get('in_band_count')})",
                flush=True,
            )

        if not exhaustive and len(completed) >= target_n:
            break

    # Finalize master manifest + selected_eligible_cohort.tsv (+ retain selected_topN_cohort.tsv) via Snakemake
    org_arg = ",".join(evaluated)
    cmd = [
        "snakemake", "-s", "workflow/03_download_refs.smk",
        "--cores", str(args.cores),
        "--resources", "ncbi_dl=1",
        "--allowed-rules", "build_manifest",
        "--forcerun", "build_manifest",
        "--config", f"organisms={org_arg}",
    ]
    rc = subprocess.run(cmd).returncode
    if rc != 0:
        sys.exit(rc)

    mode = "exhaustive" if exhaustive else f"capped at {target_n}"
    print(f"\n=== DONE ({mode}): {len(completed)} eligible panels collected after evaluating {len(evaluated)}/{len(staged)} staged organisms ===")


if __name__ == "__main__":
    main()
