#!/usr/bin/env python3
import csv
from pathlib import Path

BASE_TSV = Path("results/02_bgc_baseline/triplet_bgc_baseline.tsv")
BGC_DIR = Path("results/02_bgc_baseline/bgc_quast")
OUT_DIR = Path("results/02_bgc_baseline")

CLASSES = ["NRPS", "PKS", "hybrid", "RiPP", "terpene", "other"]


def parse_report(path: Path):
    rows = {}
    with path.open() as fh:
        cols = fh.readline().rstrip("\n").split("\t")[1:]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            rows[parts[0]] = {cols[i]: parts[i + 1] for i in range(min(len(cols), len(parts) - 1))}
    return rows


def to_i(d, key, col):
    v = d.get(key, {}).get(col)
    return int(float(v)) if v not in (None, "", "-") else 0


def main():
    triplets = list(csv.DictReader(BASE_TSV.open(), delimiter="\t"))

    # 1. Class-level totals
    cls_stats = {c: {"gt": 0, "gsa_f1": 0, "mh_f1": 0, "mh_p": 0, "mh_m": 0} for c in CLASSES}
    gt_raw = gt_inc = gsa_raw = gsa_inc = mh_raw = mh_inc = 0
    mh_mismatch = mh_unmapped = 0

    for t in triplets:
        r = parse_report(BGC_DIR / t["dataset"] / t["organism_id"] / "report.tsv")
        gt_raw += to_i(r, "# BGCs", "ground_truth")
        gt_inc += to_i(r, "# BGCs (incomplete)", "ground_truth")
        gsa_raw += to_i(r, "# BGCs", "gsa")
        gsa_inc += to_i(r, "# BGCs (incomplete)", "gsa")
        mh_raw += to_i(r, "# BGCs", "megahit")
        mh_inc += to_i(r, "# BGCs (incomplete)", "megahit")
        mh_mismatch += to_i(r, "# product type mismatches to ref.", "megahit")
        mh_unmapped += to_i(r, "# unmapped BGCs to ref.", "megahit")

        for c in CLASSES:
            cls_stats[c]["gt"] += to_i(r, f"# BGCs ({c})", "ground_truth")
            cls_stats[c]["gsa_f1"] += to_i(r, f"# full ref. BGCs, single-contig ({c})", "gsa")
            cls_stats[c]["mh_f1"] += to_i(r, f"# full ref. BGCs, single-contig ({c})", "megahit")
            cls_stats[c]["mh_p"] += to_i(r, f"# partial ref. BGCs ({c})", "megahit")
            cls_stats[c]["mh_m"] += to_i(r, f"# missed ref. BGCs ({c})", "megahit")

    # Save class summary TSV
    cls_tsv = OUT_DIR / "bgc_class_summary.tsv"
    with cls_tsv.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["bgc_class", "gt_bgcs", "gsa_full_single", "mh_full_single", "mh_partial", "mh_missed", "mh_f1_pct"])
        for c in CLASSES:
            s = cls_stats[c]
            pct = (100.0 * s["mh_f1"] / s["gt"]) if s["gt"] else 0.0
            w.writerow([c, s["gt"], s["gsa_f1"], s["mh_f1"], s["mh_p"], s["mh_m"], f"{pct:.1f}"])

    print("=== BGC CLASS BREAKDOWN (99 TRIPLETS) ===")
    print(f"{'Class':<10} {'GT':>5} {'GSA_F1':>7} {'MH_F1':>6} {'MH_P':>6} {'MH_M':>6} {'MH_Intact%':>11}")
    print("-" * 56)
    tot_gt = sum(s["gt"] for s in cls_stats.values())
    for c in CLASSES:
        s = cls_stats[c]
        pct = (100.0 * s["mh_f1"] / s["gt"]) if s["gt"] else 0.0
        print(f"{c:<10} {s['gt']:>5} {s['gsa_f1']:>7} {s['mh_f1']:>6} {s['mh_p']:>6} {s['mh_m']:>6} {pct:>10.1f}%")
    print(f"Class sum check: {tot_gt} vs GT total {gt_raw}")

    print("\n=== CONTIG-EDGE TRUNCATION & DISCORDANCE ===")
    print(f"GT      incomplete/raw: {gt_inc:4d} / {gt_raw:4d} ({100*gt_inc/gt_raw:.1f}%)")
    print(f"GSA     incomplete/raw: {gsa_inc:4d} / {gsa_raw:4d} ({100*gsa_inc/gsa_raw:.1f}%)")
    print(f"MEGAHIT incomplete/raw: {mh_inc:4d} / {mh_raw:4d} ({100*mh_inc/mh_raw:.1f}%)")
    print(f"MEGAHIT product mismatches: {mh_mismatch} | unmapped raw BGCs: {mh_unmapped}")

    # 2. MEGAHIT genome fraction buckets
    gfs = [float(t["megahit_gf_pct"]) for t in triplets]
    print("\n=== MEGAHIT GENOME FRACTION DISTRIBUTION (n=99) ===")
    print(f"  GF >= 90%: {sum(x >= 90 for x in gfs)}")
    print(f"  80-90%   : {sum(80 <= x < 90 for x in gfs)}")
    print(f"  50-80%   : {sum(50 <= x < 80 for x in gfs)}")
    print(f"  < 50%    : {sum(x < 50 for x in gfs)}")

    # 3. Inspect the 2 GSA < GT organisms
    print("\n=== AUDIT: 2 GSA < GT ORGANISMS ===")
    for oid in ("Flavobacteriaceae_bacterium_UJ101_genomic", "Ruegeria_pomeroyi_DSS-3_genomic"):
        print(f"\n[{oid}]")
        org_dir = BGC_DIR / "marine" / oid
        for fname in ("report.tsv", "bgcs_comparison.tsv", "detailed_report.tsv"):
            p = org_dir / fname
            if p.exists() and fname != "report.tsv":
                print(f"  -- {fname} --")
                print(p.read_text()[:1000])
        r = parse_report(org_dir / "report.tsv")
        for k in ("# BGCs", "# BGCs (complete)", "# BGCs (incomplete)",
                  "# full ref. BGCs, single-contig", "# partial ref. BGCs", "# missed ref. BGCs",
                  "Total BGC span in bp"):
            if k in r:
                print(f"  {k:<36} GT={r[k].get('ground_truth')} GSA={r[k].get('gsa')} MH={r[k].get('megahit')}")

    print(f"\nSaved: {cls_tsv}")


if __name__ == "__main__":
    main()
