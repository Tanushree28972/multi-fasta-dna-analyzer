"""
MULTIPLE DNA FASTA COMPARISON TOOL
==================================

Put ANY number of DNA FASTA files in the input folder.

The program automatically:
- Finds all .fasta / .fa / .fas files
- Reads every DNA sequence
- Calculates A/T/G/C count and percentage
- Calculates GC count, GC%, AT%, GC/AT ratio
- Calculates purine/pyrimidine content
- Calculates nucleotide entropy
- Calculates sequence length and molecular weight
- Calculates codon usage and frequent codons
- Counts ATG and stop codons
- Calculates pairwise similarity for ALL sequences
- Creates an all-vs-all similarity matrix
- Creates a similarity heatmap
- Creates GC% graph
- Creates sequence length graph
- Creates codon-usage graph
- Creates a consensus sequence
- Finds variable positions
- Saves Excel and CSV reports
- Saves the consensus as FASTA

Install packages in VS Code Terminal:
    pip install biopython pandas matplotlib openpyxl seaborn

Then put your FASTA files inside:
    DNA_sequences

Run this file.
"""

from pathlib import Path
from collections import Counter
from math import log2
import itertools

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import molecular_weight


# ============================================================
# 1. FOLDER SETTINGS
# ============================================================

# Create a folder named "DNA_sequences" next to this Python file.
BASE_DIR = Path(__file__).resolve().parent
INPUT_DIR = BASE_DIR / "DNA_sequences"
OUTPUT_DIR = BASE_DIR / "DNA_comparison_results"

INPUT_DIR.mkdir(exist_ok=True)
OUTPUT_DIR.mkdir(exist_ok=True)


# ============================================================
# 2. READ FASTA FILES
# ============================================================

def read_fasta(filename):
    records = list(SeqIO.parse(filename, "fasta"))

    if not records:
        raise ValueError(f"No FASTA sequence found in {filename}")

    if len(records) > 1:
        print(
            f"Warning: {filename.name} contains {len(records)} records. "
            f"Only the first record will be analyzed."
        )

    record = records[0]

    sequence = (
        str(record.seq)
        .upper()
        .replace(" ", "")
        .replace("\n", "")
    )

    valid_bases = set("ATGC")
    invalid = set(sequence) - valid_bases

    if invalid:
        raise ValueError(
            f"{filename.name} contains non-DNA characters: "
            f"{sorted(invalid)}"
        )

    return record.id, sequence


# ============================================================
# 3. BASIC DNA ANALYSIS
# ============================================================

def basic_analysis(sequence):

    length = len(sequence)

    A = sequence.count("A")
    T = sequence.count("T")
    G = sequence.count("G")
    C = sequence.count("C")

    GC = G + C
    AT = A + T

    purines = A + G
    pyrimidines = T + C

    entropy = 0

    for count in [A, T, G, C]:
        if count:
            p = count / length
            entropy -= p * log2(p)

    return {
        "Length (bp)": length,
        "A count": A,
        "T count": T,
        "G count": G,
        "C count": C,
        "A %": A / length * 100 if length else 0,
        "T %": T / length * 100 if length else 0,
        "G %": G / length * 100 if length else 0,
        "C %": C / length * 100 if length else 0,
        "GC count": GC,
        "GC %": GC / length * 100 if length else 0,
        "AT count": AT,
        "AT %": AT / length * 100 if length else 0,
        "GC/AT ratio": GC / AT if AT else 0,
        "Purine count": purines,
        "Purine %": purines / length * 100 if length else 0,
        "Pyrimidine count": pyrimidines,
        "Pyrimidine %": pyrimidines / length * 100 if length else 0,
        "Nucleotide entropy": entropy,
    }


# ============================================================
# 4. CODON ANALYSIS
# ============================================================

def codon_analysis(sequence):

    codons = [
        sequence[i:i + 3]
        for i in range(0, len(sequence) - 2, 3)
    ]

    counts = Counter(codons)

    stop_codons = ["TAA", "TAG", "TGA"]

    stop_count = sum(
        counts.get(codon, 0)
        for codon in stop_codons
    )

    return {
        "Total codons": len(codons),
        "Unique codons": len(counts),
        "Codon diversity %": len(counts) / 64 * 100,
        "ATG count": counts.get("ATG", 0),
        "TAA count": counts.get("TAA", 0),
        "TAG count": counts.get("TAG", 0),
        "TGA count": counts.get("TGA", 0),
        "Stop codon count": stop_count,
        "Most frequent codon": (
            counts.most_common(1)[0][0]
            if counts else "None"
        ),
        "Most frequent codon count": (
            counts.most_common(1)[0][1]
            if counts else 0
        ),
        "Top 5 codons": counts.most_common(5),
        "All codon counts": counts,
    }


# ============================================================
# 5. HOMOPOLYMER
# ============================================================

def longest_homopolymer(sequence):

    if not sequence:
        return "", 0

    longest_base = sequence[0]
    longest_length = 1

    current_base = sequence[0]
    current_length = 1

    for base in sequence[1:]:

        if base == current_base:
            current_length += 1
        else:
            current_base = base
            current_length = 1

        if current_length > longest_length:
            longest_length = current_length
            longest_base = current_base

    return longest_base, longest_length


# ============================================================
# 6. PAIRWISE GLOBAL ALIGNMENT
# ============================================================

def pairwise_comparison(seq1, seq2):

    aligner = PairwiseAligner()

    aligner.mode = "global"
    aligner.match_score = 1
    aligner.mismatch_score = 0
    aligner.open_gap_score = -1
    aligner.extend_gap_score = -0.5

    alignment = aligner.align(seq1, seq2)[0]

    coordinates = alignment.coordinates

    matches = 0
    mismatches = 0
    gaps = 0

    for i in range(coordinates.shape[1] - 1):

        s1_start = coordinates[0, i]
        s1_end = coordinates[0, i + 1]

        s2_start = coordinates[1, i]
        s2_end = coordinates[1, i + 1]

        len1 = s1_end - s1_start
        len2 = s2_end - s2_start

        if len1 == len2:

            part1 = seq1[s1_start:s1_end]
            part2 = seq2[s2_start:s2_end]

            for a, b in zip(part1, part2):

                if a == b:
                    matches += 1
                else:
                    mismatches += 1

        else:
            gaps += abs(len1 - len2)

    alignment_length = (
        matches +
        mismatches +
        gaps
    )

    similarity = (
        matches / alignment_length * 100
        if alignment_length
        else 0
    )

    return {
        "Similarity %": similarity,
        "Matches": matches,
        "Mismatches": mismatches,
        "Gaps": gaps,
        "Alignment length": alignment_length,
        "Alignment score": alignment.score,
    }


# ============================================================
# 7. CONSENSUS
# ============================================================

def consensus_sequence(sequences):

    max_length = max(
        len(sequence)
        for sequence in sequences
    )

    consensus = []

    for i in range(max_length):

        bases = [
            sequence[i]
            for sequence in sequences
            if i < len(sequence)
        ]

        if bases:
            consensus.append(
                Counter(bases).most_common(1)[0][0]
            )

    return "".join(consensus)


# ============================================================
# 8. VARIABLE POSITIONS
# ============================================================

def find_variable_positions(names, sequences):

    max_length = max(
        len(sequence)
        for sequence in sequences.values()
    )

    rows = []

    for i in range(max_length):

        bases = [
            sequences[name][i]
            if i < len(sequences[name])
            else "-"
            for name in names
        ]

        if len(set(bases)) > 1:

            row = {
                "Position": i + 1
            }

            for name, base in zip(names, bases):
                row[name] = base

            rows.append(row)

    return rows


# ============================================================
# 9. SEQUENCE ANALYSIS
# ============================================================

def analyze_sequence(name, sequence):

    basic = basic_analysis(sequence)
    codon = codon_analysis(sequence)

    homo_base, homo_length = longest_homopolymer(
        sequence
    )

    try:
        mw = molecular_weight(
            sequence,
            seq_type="DNA"
        )
    except Exception:
        mw = None

    result = dict(basic)

    result.update({
        "Total codons": codon["Total codons"],
        "Unique codons": codon["Unique codons"],
        "Codon diversity %": codon["Codon diversity %"],
        "ATG count": codon["ATG count"],
        "TAA count": codon["TAA count"],
        "TAG count": codon["TAG count"],
        "TGA count": codon["TGA count"],
        "Stop codon count": codon["Stop codon count"],
        "Most frequent codon": codon["Most frequent codon"],
        "Most frequent codon count": codon["Most frequent codon count"],
        "Longest homopolymer": f"{homo_base}{homo_length}",
        "Molecular weight (Da)": mw,
    })

    return result, codon["All codon counts"]


# ============================================================
# 10. FIND ALL FASTA FILES
# ============================================================

def find_fasta_files():

    extensions = {
        ".fasta",
        ".fa",
        ".fas"
    }

    files = [
        file
        for file in INPUT_DIR.iterdir()
        if file.is_file()
        and file.suffix.lower() in extensions
    ]

    return sorted(files)


# ============================================================
# 11. CREATE GRAPHS
# ============================================================

def create_graphs(names, results, similarity_matrix, codon_counts):

    # ------------------------------
    # GC percentage
    # ------------------------------

    plt.figure(figsize=(10, 6))

    gc_values = [
        results[name]["GC %"]
        for name in names
    ]

    plt.bar(
        names,
        gc_values
    )

    plt.title("GC Content Comparison")
    plt.xlabel("Sequence")
    plt.ylabel("GC (%)")

    plt.xticks(
        rotation=45,
        ha="right"
    )

    plt.tight_layout()

    plt.savefig(
        OUTPUT_DIR / "01_GC_percentage.png",
        dpi=300
    )

    plt.close()


    # ------------------------------
    # Sequence length
    # ------------------------------

    plt.figure(figsize=(10, 6))

    lengths = [
        results[name]["Length (bp)"]
        for name in names
    ]

    plt.bar(
        names,
        lengths
    )

    plt.title("DNA Sequence Length Comparison")
    plt.xlabel("Sequence")
    plt.ylabel("Length (bp)")

    plt.xticks(
        rotation=45,
        ha="right"
    )

    plt.tight_layout()

    plt.savefig(
        OUTPUT_DIR / "02_sequence_length.png",
        dpi=300
    )

    plt.close()


    # ------------------------------
    # A/T/G/C composition
    # ------------------------------

    composition = pd.DataFrame({
        name: [
            results[name]["A %"],
            results[name]["T %"],
            results[name]["G %"],
            results[name]["C %"]
        ]
        for name in names
    }, index=["A", "T", "G", "C"])

    composition.plot(
        kind="bar",
        figsize=(12, 7)
    )

    plt.title("A/T/G/C Composition")
    plt.xlabel("Nucleotide")
    plt.ylabel("Percentage (%)")

    plt.xticks(
        rotation=0
    )

    plt.tight_layout()

    plt.savefig(
        OUTPUT_DIR / "03_ATGC_composition.png",
        dpi=300
    )

    plt.close()


    # ------------------------------
    # Similarity heatmap
    # ------------------------------

    plt.figure(
        figsize=(
            max(8, len(names) * 0.7),
            max(7, len(names) * 0.6)
        )
    )

    sns.heatmap(
        similarity_matrix,
        annot=True,
        fmt=".1f",
        cmap="viridis",
        vmin=0,
        vmax=100
    )

    plt.title("DNA Sequence Similarity Heatmap")
    plt.xlabel("Sequence")
    plt.ylabel("Sequence")

    plt.tight_layout()

    plt.savefig(
        OUTPUT_DIR / "04_similarity_heatmap.png",
        dpi=300
    )

    plt.close()


    # ------------------------------
    # Codon usage
    # ------------------------------

    total_codons = Counter()

    for counts in codon_counts.values():
        total_codons.update(counts)

    top_codons = [
        codon
        for codon, count
        in total_codons.most_common(15)
    ]

    if top_codons:

        plt.figure(
            figsize=(14, 7)
        )

        codon_table = pd.DataFrame({
            name: [
                codon_counts[name].get(codon, 0)
                for codon in top_codons
            ]
            for name in names
        }, index=top_codons)

        codon_table.plot(
            kind="bar",
            figsize=(14, 7)
        )

        plt.title(
            "Top 15 Codon Usage Across Sequences"
        )

        plt.xlabel("Codon")
        plt.ylabel("Count")

        plt.xticks(
            rotation=45
        )

        plt.tight_layout()

        plt.savefig(
            OUTPUT_DIR / "05_codon_usage.png",
            dpi=300
        )

        plt.close()


# ============================================================
# 12. MAIN PROGRAM
# ============================================================

def main():

    fasta_files = find_fasta_files()

    if len(fasta_files) < 2:

        print("\nNo comparison performed.")

        print(
            f"Please put at least 2 DNA FASTA files inside:\n"
            f"{INPUT_DIR.resolve()}"
        )

        return

    print("\n" + "=" * 75)
    print("MULTIPLE DNA SEQUENCE COMPARISON")
    print("=" * 75)

    print(
        f"\nFound {len(fasta_files)} FASTA files."
    )

    names = []
    sequences = {}

    # ------------------------------
    # Read every FASTA file
    # ------------------------------

    for fasta_file in fasta_files:

        try:

            name, sequence = read_fasta(
                fasta_file
            )

            names.append(name)
            sequences[name] = sequence

            print(
                f"Loaded: {fasta_file.name} "
                f"({len(sequence)} bp)"
            )

        except Exception as error:

            print(
                f"Skipped {fasta_file.name}: {error}"
            )


    if len(sequences) < 2:

        print(
            "\nNot enough valid DNA sequences."
        )

        return


    # ------------------------------
    # Individual analysis
    # ------------------------------

    results = {}
    codon_counts = {}

    for name in names:

        result, codons = analyze_sequence(
            name,
            sequences[name]
        )

        results[name] = result
        codon_counts[name] = codons

        print(
            f"\n{name}: "
            f"{result['Length (bp)']} bp | "
            f"GC = {result['GC %']:.2f}% | "
            f"Most frequent codon = "
            f"{result['Most frequent codon']}"
        )


    # ------------------------------
    # Pairwise similarity
    # ------------------------------

    similarity_matrix = pd.DataFrame(
        100.0,
        index=names,
        columns=names
    )

    pairwise_rows = []

    print("\n" + "=" * 75)
    print("ALL-VS-ALL SIMILARITY")
    print("=" * 75)

    for name1, name2 in itertools.combinations(
        names,
        2
    ):

        comparison = pairwise_comparison(
            sequences[name1],
            sequences[name2]
        )

        similarity_matrix.loc[
            name1,
            name2
        ] = comparison["Similarity %"]

        similarity_matrix.loc[
            name2,
            name1
        ] = comparison["Similarity %"]

        pairwise_rows.append({
            "Sequence 1": name1,
            "Sequence 2": name2,
            **comparison
        })

        print(
            f"{name1} vs {name2}: "
            f"{comparison['Similarity %']:.2f}%"
        )


    # ------------------------------
    # Consensus
    # ------------------------------

    consensus = consensus_sequence(
        list(sequences.values())
    )

    variable_rows = find_variable_positions(
        names,
        sequences
    )

    print("\n" + "=" * 75)
    print("CONSENSUS")
    print("=" * 75)

    print(
        f"Consensus length: {len(consensus)} bp"
    )

    print(
        f"Variable positions: {len(variable_rows)}"
    )


    # ------------------------------
    # Save consensus FASTA
    # ------------------------------

    consensus_file = (
        OUTPUT_DIR /
        "multiple_sequence_consensus.fasta"
    )

    with open(
        consensus_file,
        "w",
        encoding="utf-8"
    ) as file:

        file.write(
            ">multiple_sequence_consensus\n"
        )

        for i in range(
            0,
            len(consensus),
            80
        ):

            file.write(
                consensus[i:i + 80] +
                "\n"
            )


    # ------------------------------
    # Save similarity matrix
    # ------------------------------

    similarity_matrix.to_csv(
        OUTPUT_DIR /
        "similarity_matrix.csv"
    )


    # ------------------------------
    # Save sequence statistics
    # ------------------------------

    statistics_df = pd.DataFrame(
        results
    ).T

    statistics_df.to_csv(
        OUTPUT_DIR /
        "sequence_statistics.csv"
    )


    # ------------------------------
    # Save pairwise results
    # ------------------------------

    pairwise_df = pd.DataFrame(
        pairwise_rows
    )

    pairwise_df.to_csv(
        OUTPUT_DIR /
        "pairwise_comparisons.csv",
        index=False
    )


    # ------------------------------
    # Save variable positions
    # ------------------------------

    variable_df = pd.DataFrame(
        variable_rows
    )

    variable_df.to_csv(
        OUTPUT_DIR /
        "variable_positions.csv",
        index=False
    )


    # ------------------------------
    # Save codon usage
    # ------------------------------

    all_codons = sorted(
        set().union(
            *[
                set(codons.keys())
                for codons
                in codon_counts.values()
            ]
        )
    )

    codon_rows = []

    for codon in all_codons:

        row = {
            "Codon": codon
        }

        for name in names:

            row[name] = (
                codon_counts[name]
                .get(codon, 0)
            )

        codon_rows.append(row)

    codon_df = pd.DataFrame(
        codon_rows
    )

    codon_df.to_csv(
        OUTPUT_DIR /
        "codon_usage.csv",
        index=False
    )


    # ------------------------------
    # Excel workbook
    # ------------------------------

    excel_file = (
        OUTPUT_DIR /
        "MULTIPLE_DNA_ANALYSIS.xlsx"
    )

    with pd.ExcelWriter(
        excel_file,
        engine="openpyxl"
    ) as writer:

        statistics_df.to_excel(
            writer,
            sheet_name="Sequence Statistics"
        )

        similarity_matrix.to_excel(
            writer,
            sheet_name="Similarity Matrix"
        )

        pairwise_df.to_excel(
            writer,
            sheet_name="Pairwise Comparisons",
            index=False
        )

        codon_df.to_excel(
            writer,
            sheet_name="Codon Usage",
            index=False
        )

        variable_df.to_excel(
            writer,
            sheet_name="Variable Positions",
            index=False
        )


    # ------------------------------
    # Create graphs
    # ------------------------------

    create_graphs(
        names,
        results,
        similarity_matrix,
        codon_counts
    )


    # ------------------------------
    # Final message
    # ------------------------------

    print("\n" + "=" * 75)
    print("ANALYSIS COMPLETE")
    print("=" * 75)

    print(
        f"\nResults saved in:\n"
        f"{OUTPUT_DIR.resolve()}"
    )

    print("\nGenerated files:")

    for file in sorted(
        OUTPUT_DIR.iterdir()
    ):

        print(
            "  -",
            file.name
        )


if __name__ == "__main__":
    main()