"""Shared paths and IQ-TREE settings."""

from pathlib import Path
import csv
import subprocess


FINAL_DIR = Path("/Users/zengshihang/Desktop/Phd/PUBH 6860 Bioinformatics/Final")
PROJECT_DIR = FINAL_DIR / "BRCA1_reproducible"

ALIGNMENT_DIR = PROJECT_DIR / "alignments"
TABLE_DIR = PROJECT_DIR / "tables"
TREE_DIR = PROJECT_DIR / "trees"
PHYLOGENY_DIR = PROJECT_DIR / "phylogeny"

IQTREE = str(
    FINAL_DIR.parent
    / "Lab 2/tools/iqtree-2.4.0-macOS-arm/bin/iqtree2"
)
SEED = 20261123
WORKERS = 8

DATASETS = {
    "ClustalOmega": ALIGNMENT_DIR / "BRCA1_ClustalOmega_alignment.fasta",
    "MUSCLE": ALIGNMENT_DIR / "BRCA1_MUSCLE_alignment.fasta",
    "ClustalOmega_filtered": ALIGNMENT_DIR / "ClustalOmega_gap_filtered.fasta",
    "MUSCLE_filtered": ALIGNMENT_DIR / "MUSCLE_gap_filtered.fasta",
}

for folder in (TABLE_DIR, TREE_DIR, PHYLOGENY_DIR):
    folder.mkdir(parents=True, exist_ok=True)


def write_tsv(rows, filename):
    with (TABLE_DIR / filename).open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=rows[0], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def run_iqtree(arguments, prefix):
    prefix.parent.mkdir(parents=True, exist_ok=True)
    command = [IQTREE, *arguments, "-pre", str(prefix)]

    with prefix.with_suffix(".console.log").open("w") as output:
        subprocess.run(command, stdout=output, stderr=subprocess.STDOUT, check=True)
