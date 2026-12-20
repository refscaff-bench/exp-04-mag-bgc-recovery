#!/usr/bin/env python3
import csv
import re
from collections import defaultdict
from pathlib import Path

BASE = Path("data/raw")
OUT_DIR = Path("results/01_triplet_selection")
OUT_DIR.mkdir(parents=True, exist_ok=True)

DATASETS = {
    "marine": {
        "ref_dir": BASE / "references/marine_ref",
        "megahit_fasta": BASE / "megahit_assemblies/marine_ma/marmgCAMI2_short_read_pooled_megahit_assembly_f1k_clean.fasta",
        "megahit_binning": BASE / "metadata/binning/genome_binning/marine_dataset/data/ground_truth/marine_megahit.binning",
        "gsa_binning": BASE / "metadata/binning/genome_binning/marine_dataset/data/ground_truth/gsa_pooled_mapping_short.binning",
        "genome_to_id": BASE / "gsa_assemblies/marine_gsa/genome_to_id.tsv",
    },
    "plant_associated": {
        "ref_dir": BASE / "references/plant_associated_ref",
        "megahit_fasta": BASE / "megahit_assemblies/plant_associated_ma/rhimgCAMI2_short_read_pooled_megahit_f1k.clean.fasta",
        "megahit_binning": BASE / "metadata/binning/genome_binning/plant_associated_dataset/data/ground_truth/rhizosphere_megahit.binning",
        "gsa_binning": BASE / "metadata/binning/genome_binning/plant_associated_dataset/data/ground_truth/rhizosphere_short_read_pooled_gsa.binning",
        "genome_to_id": BASE / "gsa_assemblies/plant_associated_gsa/genome_to_id.tsv",
    },
    "strain_madness": {
        "ref_dir": BASE / "references/strain_madness_ref",
        "megahit_fasta": BASE / "megahit_assemblies/strain_madness_ma/strmgCAMI2_short_read_pooled_megahit_assembly_f1k.clean.fasta",
        "megahit_binning": BASE / "metadata/binning/genome_binning/strain_madness_dataset/data/ground_truth/strain_madness_megahit.binning",
        "gsa_binning": BASE / "metadata/binning/genome_binning/strain_madness_dataset/data/ground_truth/gsa_pooled_mapping.binning",
        "genome_to_id": None,
    },
}


def norm(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", name)


def load_references(ref_dir: Path):
    refs = {}
    norm_lookup = {}
    for fai in sorted(ref_dir.glob("*.fasta.fai")):
        stem = fai.name[:-len(".fasta.fai")]
        n_contigs = 0
        total_bp = 0
        with fai.open() as fh:
            for line in fh:
                if not line.strip():
                    continue
                n_contigs += 1
                total_bp += int(line.split("\t")[1])
        refs[stem] = (n_contigs, total_bp)
        key = norm(stem)
        if key in norm_lookup:
            raise ValueError(f"Normalized name collision: {stem} vs {norm_lookup[key]}")
        norm_lookup[key] = stem
    return refs, norm_lookup


def load_fasta_ids(fasta_path: Path):
    ids = set()
    with fasta_path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                ids.add(line[1:].split()[0])
    return ids


def load_otu_map(path: Path, refs: dict, norm_lookup: dict):
    otu_map = {}
    if path is None or not path.exists():
        return otu_map
    with path.open() as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            otu_id = parts[0]
            stem = Path(parts[1]).stem
            if stem in refs:
                otu_map[otu_id] = stem
            elif norm(stem) in norm_lookup:
                otu_map[otu_id] = norm_lookup[norm(stem)]
    return otu_map


def parse_binning(path: Path, refs: dict, norm_lookup: dict, otu_map: dict, allowed_seqs=None):
    all_seqs = defaultdict(set)
    f1k_seqs = defaultdict(set)
    unmatched = set()
    seq_idx, bin_idx, len_idx = 0, 1, -1

    with path.open() as fh:
        for line in fh:
            if line.startswith("@@"):
                cols = line.lstrip("@").strip().split("\t")
                seq_idx = cols.index("SEQUENCEID")
                bin_idx = cols.index("BINID")
                len_idx = cols.index("LENGTH")
                continue
            if not line.strip() or line.startswith("@"):
                continue
            parts = line.rstrip("\n").split("\t")
            seq_id = parts[seq_idx]
            if allowed_seqs is not None and seq_id not in allowed_seqs:
                continue
            raw_bin = parts[bin_idx]
            length = int(parts[len_idx])

            target = otu_map.get(raw_bin, raw_bin)
            if target not in refs:
                target = norm_lookup.get(norm(target))
            if target is None:
                unmatched.add(raw_bin)
                continue

            all_seqs[target].add(seq_id)
            if length >= 1000:
                f1k_seqs[target].add(seq_id)

    return all_seqs, f1k_seqs, unmatched


def main():
    rows = []
    diffs = []
    print(f"{'Dataset':<18} {'Refs':>5} {'GT<5':>5} {'MH>100':>7} {'GT<5&MH>100':>12} {'+GSA<5(all)':>12} {'+GSA<5(1k)':>11} {'UnmatchedMH':>12}")
    print("-" * 92)

    for ds, cfg in DATASETS.items():
        refs, norm_lookup = load_references(cfg["ref_dir"])
        otu_map = load_otu_map(cfg["genome_to_id"], refs, norm_lookup)
        mh_fasta_ids = load_fasta_ids(cfg["megahit_fasta"])

        mh_seqs, _, unmatched_mh = parse_binning(
            cfg["megahit_binning"], refs, norm_lookup, {}, allowed_seqs=mh_fasta_ids
        )
        gsa_all, gsa_1k, _ = parse_binning(
            cfg["gsa_binning"], refs, norm_lookup, otu_map
        )

        n_gt = n_mh = n_pair = n_trip_all = n_trip_1k = 0

        for bin_id, (gt_c, gt_bp) in sorted(refs.items()):
            c_mh = len(mh_seqs.get(bin_id, ()))
            c_gsa_all = len(gsa_all.get(bin_id, ()))
            c_gsa_1k = len(gsa_1k.get(bin_id, ()))

            pass_gt = gt_c < 5
            pass_mh = c_mh > 100
            pass_gsa_all = 0 < c_gsa_all < 5
            pass_gsa_1k = 0 < c_gsa_1k < 5

            n_gt += int(pass_gt)
            n_mh += int(pass_mh)
            n_pair += int(pass_gt and pass_mh)
            n_trip_all += int(pass_gt and pass_mh and pass_gsa_all)
            n_trip_1k += int(pass_gt and pass_mh and pass_gsa_1k)

            if (pass_gt and pass_mh) and (pass_gsa_all != pass_gsa_1k):
                diffs.append((ds, bin_id, gt_c, c_mh, c_gsa_all, c_gsa_1k))

            rows.append({
                "dataset": ds,
                "bin_id": bin_id,
                "gt_contigs": gt_c,
                "gt_bp": gt_bp,
                "megahit_contigs": c_mh,
                "gsa_contigs_all": c_gsa_all,
                "gsa_contigs_1k": c_gsa_1k,
                "pass_triplet_gsa_all": int(pass_gt and pass_mh and pass_gsa_all),
                "pass_triplet_gsa_1k": int(pass_gt and pass_mh and pass_gsa_1k),
            })

        print(f"{ds:<18} {len(refs):>5} {n_gt:>5} {n_mh:>7} {n_pair:>12} {n_trip_all:>12} {n_trip_1k:>11} {len(unmatched_mh):>12}")

    out_tsv = OUT_DIR / "cami2_all_organisms.tsv"
    with out_tsv.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    print("-" * 92)
    print(f"Saved: {out_tsv} ({len(rows)} organisms)")
    if diffs:
        print("\nOrganisms differing between GSA(all)<5 and GSA(>=1k)<5:")
        for d in diffs:
            print(f"  {d[0]} | {d[1]} | GT={d[2]} | MH={d[3]} | GSA_all={d[4]} | GSA_1k={d[5]}")


if __name__ == "__main__":
    main()
