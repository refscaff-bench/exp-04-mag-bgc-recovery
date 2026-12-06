#!/usr/bin/env python3
"""
Demultiplex CAMI2 pooled Gold Standard Assemblies (GSA) into per-organism FASTAs
across all Hard Mode benchmark pairs (297 Marine + 13 Plant-Associated = 310).
"""

import argparse
import gzip
from collections import defaultdict
from pathlib import Path

DATASET_CONFIGS = {
    "marine": {
        "gt_dir": Path("data/benchmark_ready/marine/ground_truth"),
        "gsa_out_dir": Path("data/benchmark_ready/marine/gsa"),
        "gsa_fasta_gz": Path("data/gsa_assemblies/marine_gsa/anonymous_gsa_pooled.fasta.gz"),
        "genome_to_id": Path("data/gsa_assemblies/marine_gsa/genome_to_id.tsv"),
        "gsa_binning": Path("data/metadata/binning/genome_binning/marine_dataset/data/ground_truth/gsa_pooled_mapping_short.binning"),
        "qc_out": Path("data/gsa_assemblies/marine_gsa/marine_gsa_demux_qc.tsv"),
    },
    "plant_associated": {
        "gt_dir": Path("data/benchmark_ready/plant_associated/ground_truth"),
        "gsa_out_dir": Path("data/benchmark_ready/plant_associated/gsa"),
        "gsa_fasta_gz": Path("data/gsa_assemblies/plant_associated_gsa/anonymous_gsa_pooled.fasta.gz"),
        "genome_to_id": Path("data/gsa_assemblies/plant_associated_gsa/genome_to_id.tsv"),
        "gsa_binning": Path("data/metadata/binning/genome_binning/plant_associated_dataset/data/ground_truth/rhizosphere_short_read_pooled_gsa.binning"),
        "qc_out": Path("data/gsa_assemblies/plant_associated_gsa/plant_associated_gsa_demux_qc.tsv"),
    },
}

MIN_CONTIG_LEN = 1000


def norm_name(raw: str) -> str:
    stem = Path(raw.strip()).stem
    if stem.endswith((".fasta", ".fna")):
        stem = Path(stem).stem
    return stem.replace("-", "_")


def load_benchmark_organisms(gt_dir: Path) -> set[str]:
    orgs = {p.stem for p in gt_dir.glob("*.fasta")}
    if not orgs:
        raise FileNotFoundError(f"No ground_truth FASTAs found in {gt_dir}")
    return orgs


def map_otu_to_organism(genome_to_id_path: Path, target_orgs: set[str]) -> dict[str, str]:
    otu_to_org = {}
    with genome_to_id_path.open("r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(("#", "@")):
                continue
            parts = line.split("\t")
            if len(parts) >= 2:
                org = norm_name(parts[1])
                if org in target_orgs:
                    otu_to_org[parts[0].strip()] = org
    return otu_to_org


def map_contigs_to_organism(
    binning_path: Path, otu_to_org: dict[str, str], target_orgs: set[str]
) -> dict[str, str]:
    contig_to_org = {}
    seq_idx, bin_idx = 0, 1
    with binning_path.open("r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(("@Version", "@SampleID", "#")):
                continue
            if line.startswith("@@"):
                cols = line.lstrip("@").split("\t")
                seq_idx = cols.index("SEQUENCEID")
                bin_idx = cols.index("BINID")
                continue
            parts = line.split("\t")
            bin_id = parts[bin_idx].strip()
            org = otu_to_org.get(bin_id)
            if not org:
                direct = norm_name(bin_id)
                if direct in target_orgs:
                    org = direct
            if org:
                contig_to_org[parts[seq_idx].strip()] = org
    return contig_to_org


def demux_gsa(
    dataset: str,
    cfg: dict[str, Path],
    min_len: int = MIN_CONTIG_LEN,
) -> None:
    targets = load_benchmark_organisms(cfg["gt_dir"])
    otu_map = map_otu_to_organism(cfg["genome_to_id"], targets)
    contig_map = map_contigs_to_organism(cfg["gsa_binning"], otu_map, targets)

    out_dir = cfg["gsa_out_dir"]
    out_dir.mkdir(parents=True, exist_ok=True)
    handles = {org: (out_dir / f"{org}_gsa.fasta").open("w") for org in sorted(targets)}
    stats = defaultdict(lambda: {"contigs": 0, "bp": 0})

    cur_id = None
    cur_org = None
    chunks = []

    def flush() -> None:
        if cur_org and chunks:
            seq = "".join(chunks)
            if len(seq) >= min_len:
                fh = handles[cur_org]
                fh.write(f">{cur_id}\n")
                for i in range(0, len(seq), 80):
                    fh.write(seq[i : i + 80] + "\n")
                stats[cur_org]["contigs"] += 1
                stats[cur_org]["bp"] += len(seq)

    with gzip.open(cfg["gsa_fasta_gz"], "rt") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                flush()
                cur_id = line[1:].split()[0]
                cur_org = contig_map.get(cur_id)
                chunks = []
            elif cur_org is not None:
                chunks.append(line)
        flush()

    for fh in handles.values():
        fh.close()

    with cfg["qc_out"].open("w") as qc:
        qc.write("organism\tgsa_contigs_ge1kb\tgsa_total_bp\n")
        for org in sorted(targets):
            qc.write(f"{org}\t{stats[org]['contigs']}\t{stats[org]['bp']}\n")

    total_contigs = sum(stats[org]["contigs"] for org in targets)
    recovered = sum(1 for org in targets if stats[org]["contigs"] > 0)
    zero_cov = [org for org in sorted(targets) if stats[org]["contigs"] == 0]

    print("=" * 72)
    print(f"[{dataset.upper()}] GSA DEMULTIPLEXING SUMMARY")
    print("=" * 72)
    print(f"Benchmark Organisms Matched          : {len(targets)}")
    print(f"Total GSA Contigs Assigned (>= {min_len} bp): {total_contigs:,}")
    print(f"Organisms with GSA Contigs >= {min_len} bp: {recovered}/{len(targets)} ({len(zero_cov)} dropouts)")
    if zero_cov:
        print("Zero-coverage GSA dropouts           :", ", ".join(zero_cov))
    print(f"QC Summary Table                     : {cfg['qc_out']}")
    print("=" * 72)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Demultiplex CAMI2 pooled GSA FASTAs.")
    parser.add_argument(
        "--dataset",
        choices=["marine", "plant_associated", "all"],
        default="plant_associated",
        help="Target dataset(s) to demultiplex (default: plant_associated)",
    )
    args = parser.parse_args()
    datasets = ["marine", "plant_associated"] if args.dataset == "all" else [args.dataset]
    for ds in datasets:
        demux_gsa(ds, DATASET_CONFIGS[ds])
