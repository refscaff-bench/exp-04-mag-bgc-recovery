#!/usr/bin/env python3
import csv
import statistics
from pathlib import Path

TRIPLETS_TSV = Path("results/01_triplet_selection/selected_triplets.tsv")
QUAST_DIR = Path("results/02_bgc_baseline/quast")
BGC_DIR = Path("results/02_bgc_baseline/bgc_quast")
OUT_DIR = Path("results/02_bgc_baseline")


def parse_tsv_report(path: Path):
    rows = {}
    with path.open() as fh:
        header = fh.readline().rstrip("\n").split("\t")
        cols = header[1:]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            metric = parts[0]
            rows[metric] = {cols[i]: parts[i + 1] for i in range(min(len(cols), len(parts) - 1))}
    return cols, rows


def to_float(val, default=0.0):
    if val is None or val in ("", "-", "N/A", "nan"):
        return default
    return float(val)


def to_int(val, default=0):
    if val is None or val in ("", "-", "N/A", "nan"):
        return default
    return int(float(val))


def main():
    triplets = list(csv.DictReader(TRIPLETS_TSV.open(), delimiter="\t"))
    out_rows = []

    conservation_errors = []
    gsa_below_gt = []
    zero_bgc_orgs = []
    low_gsa_gf = []

    for t in triplets:
        ds = t["dataset"]
        oid = t["organism_id"]

        q_cols, q = parse_tsv_report(QUAST_DIR / ds / oid / "report.tsv")
        b_cols, b = parse_tsv_report(BGC_DIR / ds / oid / "report.tsv")

        assert set(q_cols) >= {"gsa", "megahit", "ground_truth"}, f"Bad QUAST cols in {oid}: {q_cols}"
        assert set(b_cols) >= {"gsa", "megahit", "ground_truth"}, f"Bad BGC-QUAST cols in {oid}: {b_cols}"

        def qget(metric, col):
            return to_float(q.get(metric, {}).get(col))

        def bget_i(metric, col):
            return to_int(b.get(metric, {}).get(col))

        def bget_f(metric, col):
            return to_float(b.get(metric, {}).get(col))

        aunga_gt = qget("auNGA", "ground_truth")
        aunga_gsa = qget("auNGA", "gsa")
        aunga_mh = qget("auNGA", "megahit")

        gf_gsa = qget("Genome fraction (%)", "gsa")
        gf_mh = qget("Genome fraction (%)", "megahit")

        gt_bgcs = bget_i("# BGCs", "ground_truth")

        gsa_raw = bget_i("# BGCs", "gsa")
        gsa_f1 = bget_i("# full ref. BGCs, single-contig", "gsa")
        gsa_fm = bget_i("# full ref. BGCs, multi-contig", "gsa")
        gsa_p = bget_i("# partial ref. BGCs", "gsa")
        gsa_m = bget_i("# missed ref. BGCs", "gsa")
        gsa_inc = bget_i("# BGCs (incomplete)", "gsa")

        mh_raw = bget_i("# BGCs", "megahit")
        mh_f1 = bget_i("# full ref. BGCs, single-contig", "megahit")
        mh_fm = bget_i("# full ref. BGCs, multi-contig", "megahit")
        mh_p = bget_i("# partial ref. BGCs", "megahit")
        mh_m = bget_i("# missed ref. BGCs", "megahit")
        mh_inc = bget_i("# BGCs (incomplete)", "megahit")

        # Audit checks
        if gt_bgcs == 0:
            zero_bgc_orgs.append((ds, oid))
        else:
            if (gsa_f1 + gsa_fm + gsa_p + gsa_m) != gt_bgcs:
                conservation_errors.append((ds, oid, "gsa", gsa_f1 + gsa_fm + gsa_p + gsa_m, gt_bgcs))
            if (mh_f1 + mh_fm + mh_p + mh_m) != gt_bgcs:
                conservation_errors.append((ds, oid, "megahit", mh_f1 + mh_fm + mh_p + mh_m, gt_bgcs))

        if gsa_f1 < gt_bgcs:
            gsa_below_gt.append((ds, oid, gt_bgcs, gsa_f1, gsa_p, gsa_m, gf_gsa))
        if gf_gsa < 99.0:
            low_gsa_gf.append((ds, oid, gf_gsa))

        out_rows.append({
            "dataset": ds,
            "organism_id": oid,
            "gt_contigs": int(t["gt_contigs"]),
            "gt_bp": int(t["gt_bp"]),
            "gsa_contigs": int(t["gsa_contigs"]),
            "megahit_contigs": int(t["megahit_contigs"]),
            "gsa_gf_pct": f"{gf_gsa:.3f}",
            "megahit_gf_pct": f"{gf_mh:.3f}",
            "gsa_nga50": int(qget("NGA50", "gsa")),
            "megahit_nga50": int(qget("NGA50", "megahit")),
            "gsa_aunga_norm": f"{(aunga_gsa / aunga_gt) if aunga_gt else 0.0:.6f}",
            "megahit_aunga_norm": f"{(aunga_mh / aunga_gt) if aunga_gt else 0.0:.6f}",
            "megahit_misassemblies": to_int(q.get("# misassemblies", {}).get("megahit")),
            "gt_bgcs": gt_bgcs,
            "gsa_raw_bgcs": gsa_raw,
            "gsa_full_single": gsa_f1,
            "gsa_full_multi": gsa_fm,
            "gsa_partial": gsa_p,
            "gsa_missed": gsa_m,
            "gsa_edge_incomplete": gsa_inc,
            "mh_raw_bgcs": mh_raw,
            "mh_full_single": mh_f1,
            "mh_full_multi": mh_fm,
            "mh_partial": mh_p,
            "mh_missed": mh_m,
            "mh_edge_incomplete": mh_inc,
            "mh_mean_bgc_bp": f"{bget_f('Mean BGC length in bp', 'megahit'):.1f}",
            "gt_mean_bgc_bp": f"{bget_f('Mean BGC length in bp', 'ground_truth'):.1f}",
            "lost_full_single": gsa_f1 - mh_f1,
            "lost_to_missed": mh_m - gsa_m,
        })

    out_tsv = OUT_DIR / "triplet_bgc_baseline.tsv"
    with out_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)

    # Cohort summary
    summary_rows = []
    for label, sub in [
        ("marine", [r for r in out_rows if r["dataset"] == "marine"]),
        ("plant_associated", [r for r in out_rows if r["dataset"] == "plant_associated"]),
        ("combined", out_rows),
    ]:
        summary_rows.append({
            "dataset": label,
            "triplets": len(sub),
            "bgc_bearing": sum(r["gt_bgcs"] > 0 for r in sub),
            "gt_bgcs": sum(r["gt_bgcs"] for r in sub),
            "gsa_full_single": sum(r["gsa_full_single"] for r in sub),
            "gsa_partial": sum(r["gsa_partial"] for r in sub),
            "gsa_missed": sum(r["gsa_missed"] for r in sub),
            "mh_full_single": sum(r["mh_full_single"] for r in sub),
            "mh_full_multi": sum(r["mh_full_multi"] for r in sub),
            "mh_partial": sum(r["mh_partial"] for r in sub),
            "mh_missed": sum(r["mh_missed"] for r in sub),
            "mh_raw_bgcs": sum(r["mh_raw_bgcs"] for r in sub),
            "mh_edge_incomplete": sum(r["mh_edge_incomplete"] for r in sub),
            "median_gsa_gf": f"{statistics.median(float(r['gsa_gf_pct']) for r in sub):.2f}",
            "median_mh_gf": f"{statistics.median(float(r['megahit_gf_pct']) for r in sub):.2f}",
            "median_mh_nga50": int(statistics.median(r["megahit_nga50"] for r in sub)),
        })

    sum_tsv = OUT_DIR / "cohort_summary.tsv"
    with sum_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    print("=== AUDIT ===")
    print(f"Triplets aggregated      : {len(out_rows)} / 99")
    print(f"State conservation errors: {len(conservation_errors)}")
    for e in conservation_errors[:5]:
        print("  ERR:", e)
    print(f"Genomes with 0 GT BGCs   : {len(zero_bgc_orgs)}")
    for z in zero_bgc_orgs:
        print("  0-BGC:", z)
    print(f"GSA Genome Fraction <99% : {len(low_gsa_gf)}")
    for l in low_gsa_gf:
        print("  LOW-GSA-GF:", l)
    print(f"GSA full_single < GT BGCs: {len(gsa_below_gt)}")
    for g in gsa_below_gt:
        print(f"  GSA<GT: {g[0]} | {g[1]} | GT={g[2]} GSA_F1={g[3]} GSA_P={g[4]} GSA_M={g[5]} GSA_GF={g[6]:.3f}%")

    print("\n=== COHORT SUMMARY ===")
    hdr = f"{'Dataset':<17} {'N':>3} {'BGC>0':>5} {'GT':>4} | {'GSA_F1':>6} {'GSA_P':>5} {'GSA_M':>5} | {'MH_F1':>5} {'MH_Fm':>5} {'MH_P':>5} {'MH_M':>5} | {'Med_MH_GF':>9} {'Med_NGA50':>9}"
    print(hdr)
    print("-" * len(hdr))
    for s in summary_rows:
        print(
            f"{s['dataset']:<17} {s['triplets']:>3} {s['bgc_bearing']:>5} {s['gt_bgcs']:>4} | "
            f"{s['gsa_full_single']:>6} {s['gsa_partial']:>5} {s['gsa_missed']:>5} | "
            f"{s['mh_full_single']:>5} {s['mh_full_multi']:>5} {s['mh_partial']:>5} {s['mh_missed']:>5} | "
            f"{s['median_mh_gf']:>8}% {s['median_mh_nga50']:>9}"
        )

    print("\n=== TOP 20 ORGANISMS BY LOST FULL SINGLE-CONTIG BGCs (GSA_F1 - MH_F1) ===")
    top = sorted(out_rows, key=lambda r: (r["lost_full_single"], r["lost_to_missed"], r["gt_bgcs"]), reverse=True)[:20]
    print(f"{'Dataset':<16} {'Organism':<46} {'GT':>3} {'GSA_F1':>6} {'MH_F1':>5} {'MH_P':>4} {'MH_M':>4} {'LostF1':>6} {'MH_GF%':>7} {'MH_Ctgs':>7}")
    print("-" * 116)
    for r in top:
        print(
            f"{r['dataset']:<16} {r['organism_id'][:45]:<46} {r['gt_bgcs']:>3} {r['gsa_full_single']:>6} "
            f"{r['mh_full_single']:>5} {r['mh_partial']:>4} {r['mh_missed']:>4} {r['lost_full_single']:>6} "
            f"{float(r['megahit_gf_pct']):>6.1f}% {r['megahit_contigs']:>7}"
        )

    print(f"\nSaved: {out_tsv}")
    print(f"Saved: {sum_tsv}")


if __name__ == "__main__":
    main()
