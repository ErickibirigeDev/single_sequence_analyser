"""Analyse a single DNA sequence from a FASTA file."""

import sys


LOW_GC_THRESHOLD = 40
HIGH_GC_THRESHOLD = 60


def read_fasta(filepath: str) -> tuple[str, str]:
    """Read one sequence record from a FASTA file.

    Sequence lines are joined together and converted to uppercase.

    Args:
        filepath: Path to the FASTA file.

    Returns:
        The FASTA header and sequence.

    Raises:
        FileNotFoundError: If the file does not exist.
        ValueError: If the FASTA structure is invalid or has no sequence.
    """
    header = None
    sequence_parts = []

    with open(filepath, "r", encoding="utf-8") as file:
        for line_number, line in enumerate(file, start=1):
            line = line.strip()
            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    raise ValueError(
                        f"Multiple FASTA records detected on line {line_number}."
                    )

                header = line[1:].strip()
                if not header:
                    raise ValueError(f"Empty FASTA header on line {line_number}.")
            else:
                if header is None:
                    raise ValueError(
                        f"Sequence found before FASTA header on line {line_number}."
                    )

                # FASTA sequences may be wrapped across lines or contain spaces.
                sequence_parts.append("".join(line.split()).upper())

    if header is None:
        raise ValueError("No FASTA header found.")

    sequence = "".join(sequence_parts)
    if not sequence:
        raise ValueError("No sequence found.")

    return header, sequence


def validate_sequence(sequence: str) -> None:
    """Check that a sequence contains only uppercase A, C, G, and T.

    Raises:
        ValueError: If the sequence is empty or contains unsupported bases.
    """
    valid_bases = "ATGC"

    if not sequence:
        raise ValueError("The DNA sequence is empty")

    invalid_bases = []
    for base in sequence:
        if base not in valid_bases and base not in invalid_bases:
            invalid_bases.append(base)

    if invalid_bases:
        invalid_characters = ", ".join(invalid_bases)
        raise ValueError(
            f"Invalid DNA characters detected: {invalid_characters}. "
            "Only A, T, G and C are accepted."
        )


def count_bases(sequence: str) -> dict[str, int]:
    """Count each DNA base in a sequence.

    The sequence should be validated first. Bases that do not appear are
    included with a count of zero.
    """
    return {
        "A": sequence.count("A"),
        "G": sequence.count("G"),
        "C": sequence.count("C"),
        "T": sequence.count("T"),
    }


def calculate_gc_content(sequence: str) -> float:
    """Calculate the percentage of bases that are G or C.

    Raises:
        ValueError: If the sequence is empty.
    """
    if not sequence:
        raise ValueError("Cannot calculate GC content of an empty sequence")

    gc_count = sequence.count("G") + sequence.count("C")
    return (gc_count / len(sequence)) * 100


def reverse_complement(sequence: str) -> str:
    """Return the reverse complement of an uppercase DNA sequence.

    Raises:
        ValueError: If the sequence contains an unsupported base.
    """
    complement = {
        "A": "T",
        "T": "A",
        "G": "C",
        "C": "G",
    }
    complementary_bases = []

    for base in sequence:
        if base not in complement:
            raise ValueError(
                f"Invalid nucleotide: {base}. Only A, T, G and C are supported."
            )
        complementary_bases.append(complement[base])

    return "".join(complementary_bases)[::-1]


def classify_gc_content(gc_percentage: float) -> str:
    """Classify GC content as low, moderate, or high.

    The project uses 40% and 60% as its classification thresholds; these
    cut-offs are not universal biological standards.

    Raises:
        ValueError: If the percentage is outside the range 0 to 100.
    """
    if not 0 <= gc_percentage <= 100:
        raise ValueError(
            f"GC percentage must be between 0 and 100, got {gc_percentage}."
        )

    if gc_percentage > HIGH_GC_THRESHOLD:
        return "High GC content"
    if gc_percentage >= LOW_GC_THRESHOLD:
        return "Moderate GC content"
    return "Low GC content"


def analyse_sequence(sequence: str) -> dict:
    """Calculate length, base counts, percentages, and GC classification."""
    length = len(sequence)
    base_counts = count_bases(sequence)
    gc_content = calculate_gc_content(sequence)
    at_content = 100 - gc_content
    gc_class = classify_gc_content(gc_content)

    base_percentages = {}
    for base, count in base_counts.items():
        base_percentages[base] = (count / length) * 100

    return {
        "length": length,
        "base_counts": base_counts,
        "base_percentages": base_percentages,
        "gc_content": gc_content,
        "at_content": at_content,
        "gc_class": gc_class,
    }


def generate_report(header: str, results: dict) -> str:
    """Format sequence analysis results as a readable report."""
    lines = [
        "==============================",
        "DNA SEQUENCE ANALYSIS REPORT",
        "==============================",
        f"Header : {header}",
        f"Length : {results['length']:,} bp",
        "",
        "Base composition",
    ]

    for base, count in results["base_counts"].items():
        percentage = results["base_percentages"][base]
        lines.append(f" {base} : {count:,} ({percentage:.2f}%)")

    lines.extend(
        [
            "",
            f"GC content : {results['gc_content']:.2f}%",
            f"AT content : {results['at_content']:.2f}%",
            f"GC class   : {results['gc_class']}",
            (
                "Note: classification uses a rough "
                f"{LOW_GC_THRESHOLD}% / {HIGH_GC_THRESHOLD}% convention."
            ),
        ]
    )
    return "\n".join(lines)


def main() -> None:
    """Read a FASTA path from the command line and print its analysis."""
    if len(sys.argv) < 2:
        print("Usage: python sequence_analyser.py <fasta_file>")
        sys.exit(1)

    filepath = sys.argv[1]

    try:
        header, sequence = read_fasta(filepath)
        validate_sequence(sequence)

        results = analyse_sequence(sequence)
        print(generate_report(header, results))

        reverse_comp = reverse_complement(sequence)
        print()
        print(f"Reverse complement (first 50 of {len(reverse_comp):,} bases):")
        print(reverse_comp[:50])
    except (ValueError, OSError) as error:
        print(f"Error: {error}")
        sys.exit(1)


if __name__ == "__main__":
    main()
