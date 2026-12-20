import csv
import json
from pathlib import Path

configfile: "config/03_refs.yaml"

RESULTS_DIR = Path(config["outputs"]["results_dir"])
STAGING_DIR = Path(config["outputs"]["staging_dir"])
PANELS_DIR = Path(config["outputs"]["panels_dir"])
LOGS_DIR = Path(config["outputs"]["logs_dir"])
TRIPLETS_DIR = Path(config["inputs"]["triplets_dir"])
STAGING_TSV = RESULTS_DIR / "staging_summary.tsv"
TARGET_COHORT_SIZE = int(config["filtering"]["target_cohort_size"])

all_rows = list(csv.DictReader(STAGING_TSV.open(), delimiter="\t"))
staged_rows = [r for r in all_rows if r["stage_status"] == "STAGED"]
ORG_TO_DS = {r["organism_id"]: r["dataset"] for r in all_rows}

# Optional CLI overrides: --config organisms="id1,id2" or --config limit_staged=25
if "organisms" in config and config["organisms"]:
    requested = [x.strip() for x in str(config["organisms"]).split(",") if x.strip()]
    TARGET_ORGS = [r["organism_id"] for r in staged_rows if r["organism_id"] in requested]
else:
    limit = int(config.get("limit_staged", 0))
    TARGET_ORGS = [r["organism_id"] for r in (staged_rows[:limit] if limit > 0 else staged_rows)]

MANIFEST_TSV = str(RESULTS_DIR / "reference_panel_manifest.tsv")
TOP_COHORT_TSV = str(RESULTS_DIR / f"selected_top{TARGET_COHORT_SIZE}_cohort.tsv")


rule all:
    input:
        expand(str(RESULTS_DIR / "status/{org}.json"), org=TARGET_ORGS),
        MANIFEST_TSV,
        TOP_COHORT_TSV


rule fetch_and_filter_ani:
    input:
        accessions=str(STAGING_DIR / "{org}/accessions.txt"),
        gt_fasta=lambda wc: str(TRIPLETS_DIR / ORG_TO_DS[wc.org] / "ground_truth" / f"{wc.org}.fasta"),
        mh_fasta=lambda wc: str(TRIPLETS_DIR / ORG_TO_DS[wc.org] / "megahit" / f"{wc.org}_megahit.fasta"),
    output:
        status=str(RESULTS_DIR / "status/{org}.json"),
    log:
        str(LOGS_DIR / "ani_{org}.log"),
    params:
        dataset=lambda wc: ORG_TO_DS[wc.org],
        panel_dir=str(PANELS_DIR / "{org}"),
        meta_dir=str(RESULTS_DIR / "per_organism/{org}"),
        work_dir=str(STAGING_DIR / "{org}/tmp_work"),
    threads: 8
    resources:
        ncbi_dl=1,
    retries: 2
    shell:
        """
        python3 scripts/03_reference_selection/fetch_and_filter_ani.py \
            --organism {wildcards.org} \
            --dataset {params.dataset} \
            --gt-fasta {input.gt_fasta} \
            --megahit-fasta {input.mh_fasta} \
            --accessions {input.accessions} \
            --status-json {output.status} \
            --panel-dir {params.panel_dir} \
            --meta-dir {params.meta_dir} \
            --work-dir {params.work_dir} \
            --log {log} \
            --config config/03_refs.yaml \
            --threads {threads}
        """


rule build_manifest:
    input:
        statuses=expand(str(RESULTS_DIR / "status/{org}.json"), org=TARGET_ORGS),
    output:
        manifest=MANIFEST_TSV,
        top_cohort=TOP_COHORT_TSV,
    run:
        # Load all existing status JSONs (so partial/incremental runs stay merged cleanly)
        ani_map = {}
        for sp in sorted((RESULTS_DIR / "status").glob("*.json")):
            d = json.loads(sp.read_text())
            ani_map[d["organism_id"]] = d

        merged = []
        for r in all_rows:
            oid = r["organism_id"]
            a = ani_map.get(oid, {})
            outcome = a.get("ani_status") or r["stage_status"]
            merged.append({
                "lostf1_rank": r["lostf1_rank"],
                "dataset": r["dataset"],
                "organism_id": oid,
                "lost_f1": r["lost_f1"],
                "gt_bgcs": r["gt_bgcs"],
                "gsa_f1": r["gsa_f1"],
                "mh_f1": r["mh_f1"],
                "mh_gf_pct": r["mh_gf_pct"],
                "mh_contigs": r["mh_contigs"],
                "resolved_taxid": r["resolved_taxid"],
                "selected_rank": r["selected_rank"],
                "staged_candidates": r["selected_candidates"],
                "excluded_self_bp": r["excluded_self_bp"],
                "final_outcome": outcome,
                "ani_tool": a.get("tool_used", ""),
                "downloaded_candidates": a.get("downloaded_candidates", ""),
                "excluded_ani_gt_99": a.get("excluded_ani_gt_max", ""),
                "in_90_99_band": a.get("in_band_count", ""),
                "selected_ref_count": a.get("selected_ref_count", ""),
                "min_gt_ani": a.get("min_gt_ani", ""),
                "max_gt_ani": a.get("max_gt_ani", ""),
                "median_draft_ani": a.get("median_draft_ani", ""),
                "panel_dir": a.get("panel_dir", ""),
            })

        with open(output.manifest, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(merged[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(merged)

        completed = [m for m in merged if m["final_outcome"] == "COMPLETED"]
        top_n = completed[:TARGET_COHORT_SIZE]
        with open(output.top_cohort, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(merged[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(top_n)

        print(f"Manifest saved ({len(merged)} rows): {output.manifest}")
        print(f"Completed panels: {len(completed)} | Top-{TARGET_COHORT_SIZE} cohort saved: {output.top_cohort}")
        for m in top_n:
            print(
                f"  Rank {int(m['lostf1_rank']):2d} | {m['organism_id']:<46} | LostF1={m['lost_f1']:>2} | "
                f"MH_GF={float(m['mh_gf_pct']):>5.1f}% | ANI={m['min_gt_ani']}-{m['max_gt_ani']}% | refs={m['selected_ref_count']}"
            )
