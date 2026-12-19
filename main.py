
#!/usr/bin/env python3
"""
BioPlex 2.0 -> Markov Clustering (MCL) Pipeline

Network identifiers:
- GeneA
- GeneB

MCL settings:
- mcxload --stream-mirror
- Inflation = 2.0
- --force-connected=y
- Retain communities with >= 3 proteins

Run:
    python3 main.py --input "/path/to/BioPlex_2.0.tsv"
"""

from __future__ import annotations

import argparse
import csv
import os
import shutil
import subprocess
import sys
from pathlib import Path


# ============================================================
# 1. PROJECT PATHS
# ============================================================

ROOT = Path(__file__).resolve().parent

DEFAULT_INPUT = ROOT / "data" / "BioPlex_2.0.tsv"

NETWORK_DIR = ROOT / "results" / "network"
COMMUNITY_DIR = ROOT / "results" / "communities"
REPORT_DIR = ROOT / "results" / "reports"

EDGE_FILE = NETWORK_DIR / "BioPlex_2.0.abc"
MATRIX_FILE = NETWORK_DIR / "BioPlex_2.0.mci"
TAB_FILE = NETWORK_DIR / "BioPlex_2.0.tab"

RAW_COMMUNITIES = COMMUNITY_DIR / "communities_I2.0.txt"
FILTERED_COMMUNITIES = COMMUNITY_DIR / "communities_ge3.txt"

COMMUNITY_STATS = REPORT_DIR / "community_sizes.csv"
SUMMARY_FILE = REPORT_DIR / "pipeline_summary.txt"


# ============================================================
# 2. FIND MCL EXECUTABLES
# ============================================================

def find_executable(name: str) -> str:
    """Find an executable in PATH or ~/local/bin."""

    found = shutil.which(name)

    if found:
        return found

    fallback = Path.home() / "local" / "bin" / name

    if fallback.is_file() and os.access(fallback, os.X_OK):
        return str(fallback)

    raise FileNotFoundError(
        f"Program '{name}' tidak ditemukan. "
        "Pastikan MCL terinstal dan PATH sudah benar."
    )


# ============================================================
# 3. CREATE OUTPUT DIRECTORIES
# ============================================================

def prepare_directories() -> None:
    """Create directories required by the pipeline."""

    for folder in (NETWORK_DIR, COMMUNITY_DIR, REPORT_DIR):
        folder.mkdir(parents=True, exist_ok=True)


# ============================================================
# 4. PREPARE NETWORK
# ============================================================

def prepare_network(input_file: Path) -> tuple[int, int]:
    """
    Read GeneA and GeneB from BioPlex TSV.

    Export interactions as an ABC edge list.

    No probability threshold is applied.
    No additional interaction filtering is performed.
    """

    if not input_file.is_file():
        raise FileNotFoundError(
            f"Dataset tidak ditemukan: {input_file}"
        )

    interactions = 0
    proteins = set()

    print("      Menggunakan kolom GeneA dan GeneB.")

    with input_file.open(
        "r",
        encoding="utf-8-sig",
        newline=""
    ) as src:

        reader = csv.DictReader(src, delimiter="\t")

        required = {"GeneA", "GeneB"}

        if not reader.fieldnames or not required.issubset(
            set(reader.fieldnames)
        ):
            raise ValueError(
                "Kolom GeneA dan GeneB tidak ditemukan. "
                f"Kolom tersedia: {reader.fieldnames}"
            )

        with EDGE_FILE.open(
            "w",
            encoding="utf-8",
            newline=""
        ) as dst:

            for row_number, row in enumerate(reader, start=2):

                gene_a = (row.get("GeneA") or "").strip()
                gene_b = (row.get("GeneB") or "").strip()

                # Validate identifiers instead of silently skipping rows.
                if not gene_a or not gene_b:
                    raise ValueError(
                        f"Gene ID kosong pada baris {row_number}."
                    )

                if not gene_a.isdigit() or not gene_b.isdigit():
                    raise ValueError(
                        f"Gene ID nonnumerik pada baris {row_number}: "
                        f"{gene_a}, {gene_b}"
                    )

                # Write interaction to ABC edge list.
                dst.write(f"{gene_a}\t{gene_b}\n")

                interactions += 1

                proteins.add(gene_a)
                proteins.add(gene_b)

    return interactions, len(proteins)


# ============================================================
# 5. LOAD NETWORK MATRIX
# ============================================================

def run_mcxload() -> None:
    """Convert ABC edge list into MCL matrix format."""

    mcxload = find_executable("mcxload")

    command = [
        mcxload,
        "-abc", str(EDGE_FILE),
        "--stream-mirror",
        "-write-tab", str(TAB_FILE),
        "-o", str(MATRIX_FILE),
    ]

    print("\n[2/4] Membentuk matriks jaringan dengan mcxload...")

    subprocess.run(command, check=True)


# ============================================================
# 6. RUN MARKOV CLUSTERING
# ============================================================

def run_mcl() -> None:
    """Run MCL using inflation parameter 2.0."""

    mcl = find_executable("mcl")

    command = [
        mcl,
        str(MATRIX_FILE),
        "-I", "2.0",
        "--force-connected=y",
        "-use-tab", str(TAB_FILE),
        "-o", str(RAW_COMMUNITIES),
    ]

    print("\n[3/4] Menjalankan Markov Clustering...")
    print("      Inflation parameter : 2.0")
    print("      Force connected     : yes")

    subprocess.run(command, check=True)


# ============================================================
# 7. FILTER COMMUNITIES AND CALCULATE STATISTICS
# ============================================================

def filter_and_summarize() -> tuple[int, int, list[int]]:
    """
    Retain communities containing at least 3 proteins.

    MCL output:
    One community per line, with protein IDs separated
    by whitespace.
    """

    total_communities = 0
    retained_communities = 0
    community_sizes = []

    with RAW_COMMUNITIES.open(
        "r",
        encoding="utf-8"
    ) as src, FILTERED_COMMUNITIES.open(
        "w",
        encoding="utf-8"
    ) as filtered:

        for line in src:

            genes = line.split()

            if not genes:
                continue

            total_communities += 1

            if len(genes) >= 3:

                filtered.write(
                    "\t".join(genes) + "\n"
                )

                retained_communities += 1
                community_sizes.append(len(genes))

    # Export community size statistics.
    with COMMUNITY_STATS.open(
        "w",
        encoding="utf-8",
        newline=""
    ) as out:

        writer = csv.writer(out)

        writer.writerow([
            "community_id",
            "number_of_proteins"
        ])

        for idx, size in enumerate(
            community_sizes,
            start=1
        ):

            writer.writerow([
                f"C{idx}",
                size
            ])

    return (
        total_communities,
        retained_communities,
        community_sizes
    )


# ============================================================
# 8. WRITE PIPELINE SUMMARY
# ============================================================

def write_summary(
    input_file: Path,
    interactions: int,
    proteins: int,
    total_communities: int,
    retained_communities: int,
    community_sizes: list[int]
) -> None:
    """Write a summary of the MCL analysis."""

    if community_sizes:

        min_size = min(community_sizes)
        max_size = max(community_sizes)
        mean_size = sum(community_sizes) / len(community_sizes)

    else:

        min_size = 0
        max_size = 0
        mean_size = 0

    lines = [
        "BIOPLEX 2.0 - MCL PIPELINE SUMMARY",
        "",
        f"Input dataset: {input_file}",
        "",
        "NETWORK INFORMATION",
        f"Interaction rows read: {interactions}",
        f"Unique Gene IDs: {proteins}",
        "",
        "MCL PARAMETERS",
        "Algorithm: Markov Clustering (MCL)",
        "Inflation parameter: 2.0",
        "Force connected: yes",
        "Input identifiers: GeneA and GeneB",
        "Probability threshold: None",
        "",
        "COMMUNITY RESULTS",
        f"Communities before size filtering: {total_communities}",
        f"Communities retained (>= 3 proteins): {retained_communities}",
        f"Minimum community size: {min_size}",
        f"Maximum community size: {max_size}",
        f"Mean community size: {mean_size:.2f}",
        "",
        "OUTPUT FILES",
        f"Edge list: {EDGE_FILE}",
        f"Matrix: {MATRIX_FILE}",
        f"Node mapping: {TAB_FILE}",
        f"Raw communities: {RAW_COMMUNITIES}",
        f"Filtered communities: {FILTERED_COMMUNITIES}",
        f"Community statistics: {COMMUNITY_STATS}",
        "",
        "NOTE",
        "Results describe the downloaded BioPlex 2.0 dataset "
        "and the preprocessing and MCL settings used in this pipeline.",
        "Community counts may differ from the published study "
        "because the exact input release and preprocessing "
        "must be verified."
    ]

    SUMMARY_FILE.write_text(
        "\n".join(lines) + "\n",
        encoding="utf-8"
    )


# ============================================================
# 9. MAIN PIPELINE
# ============================================================

def main() -> int:

    parser = argparse.ArgumentParser(
        description="BioPlex 2.0 Markov Clustering Pipeline"
    )

    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT,
        help="Path to BioPlex 2.0 TSV dataset"
    )

    args = parser.parse_args()

    input_file = args.input.expanduser().resolve()

    try:

        prepare_directories()

        # STEP 1
        print("[1/4] Membaca dataset dan menyiapkan edge list...")

        interactions, proteins = prepare_network(input_file)

        print(f"      Interaksi terbaca : {interactions:,}")
        print(f"      Gene ID unik      : {proteins:,}")
        print(f"      Edge list         : {EDGE_FILE}")

        # STEP 2
        run_mcxload()

        # STEP 3
        run_mcl()

        # STEP 4
        print("\n[4/4] Menyaring komunitas dengan minimal 3 protein...")

        total, retained, sizes = filter_and_summarize()

        write_summary(
            input_file,
            interactions,
            proteins,
            total,
            retained,
            sizes
        )

        # FINAL OUTPUT
        print("\n" + "=" * 55)
        print("PIPELINE SELESAI")
        print("=" * 55)

        print(f"Interaksi terbaca          : {interactions:,}")
        print(f"Gene ID unik               : {proteins:,}")
        print(f"Komunitas sebelum filter   : {total:,}")
        print(f"Komunitas setelah filter   : {retained:,}")

        if sizes:
            print(f"Ukuran komunitas terkecil  : {min(sizes):,}")
            print(f"Ukuran komunitas terbesar  : {max(sizes):,}")
            print(f"Rata-rata ukuran komunitas : {sum(sizes)/len(sizes):.2f}")

        print("\nLokasi hasil:")
        print(f"Komunitas : {FILTERED_COMMUNITIES}")
        print(f"Statistik : {COMMUNITY_STATS}")
        print(f"Ringkasan : {SUMMARY_FILE}")

        return 0

    except (
        FileNotFoundError,
        ValueError,
        subprocess.CalledProcessError
    ) as exc:

        print(
            f"\nERROR: {exc}",
            file=sys.stderr
        )

        return 1


if __name__ == "__main__":
    raise SystemExit(main())
