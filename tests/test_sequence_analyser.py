import unittest
from pathlib import Path

from sequence_analyser import (
    analyse_sequence,
    calculate_gc_content,
    classify_gc_content,
    count_bases,
    generate_report,
    read_fasta,
    reverse_complement,
    validate_sequence,
)


PROJECT_ROOT = Path(__file__).resolve().parents[1]
FIXTURES = Path(__file__).parent / "fixtures"
GENOME = PROJECT_ROOT / "data" / "mito_CP139510.fasta"


class TestReadFasta(unittest.TestCase):
    def test_reads_header_and_sequence(self):
        header, sequence = read_fasta(GENOME)

        self.assertEqual(len(sequence), 16570)
        self.assertEqual(
            header,
            "CP139510.1 Homo sapiens isolate NA24385 mitochondrion, complete genome",
        )

    def test_missing_header_raises_value_error(self):
        with self.assertRaises(ValueError):
            read_fasta(FIXTURES / "no_header.fasta")

    def test_missing_file_raises_file_not_found_error(self):
        with self.assertRaises(FileNotFoundError):
            read_fasta(PROJECT_ROOT / "does_not_exist.fasta")

    def test_empty_header_raises_value_error(self):
        with self.assertRaisesRegex(ValueError, "Empty FASTA header"):
            read_fasta(FIXTURES / "empty_header.fasta")

    def test_sequence_before_header_raises_value_error(self):
        with self.assertRaisesRegex(ValueError, "Sequence found before FASTA header"):
            read_fasta(FIXTURES / "sequence_before_header.fasta")

    def test_multiple_records_raise_value_error(self):
        with self.assertRaisesRegex(ValueError, "Multiple FASTA records"):
            read_fasta(FIXTURES / "multiple_records.fasta")

    def test_empty_sequence_raises_value_error(self):
        with self.assertRaisesRegex(ValueError, "No sequence found"):
            read_fasta(FIXTURES / "empty_sequence.fasta")


class TestBaseCounts(unittest.TestCase):
    def test_counts_small_sequence(self):
        self.assertEqual(
            count_bases("AACG"),
            {"A": 2, "G": 1, "C": 1, "T": 0},
        )

    def test_counts_empty_sequence(self):
        self.assertEqual(
            count_bases(""),
            {"A": 0, "G": 0, "C": 0, "T": 0},
        )

    def test_counts_genome(self):
        _, sequence = read_fasta(GENOME)

        result = count_bases(sequence)

        self.assertEqual(result, {"A": 5118, "G": 2175, "C": 5183, "T": 4094})
        self.assertEqual(sum(result.values()), len(sequence))


class TestGCContent(unittest.TestCase):
    def test_calculates_gc_content(self):
        self.assertEqual(calculate_gc_content("GGCC"), 100)
        self.assertEqual(calculate_gc_content("ATAT"), 0)
        self.assertEqual(calculate_gc_content("ACGT"), 50)

    def test_calculates_genome_gc_content(self):
        _, sequence = read_fasta(GENOME)
        self.assertAlmostEqual(calculate_gc_content(sequence), 44.41, places=2)

    def test_empty_sequence_raises_value_error(self):
        with self.assertRaisesRegex(ValueError, "empty sequence"):
            calculate_gc_content("")


class TestSequenceValidation(unittest.TestCase):
    def test_accepts_valid_sequence(self):
        validate_sequence("ACGTACGT")

    def test_rejects_unsupported_bases(self):
        for sequence, invalid_base in (("ACGTN", "N"), ("ACGTX", "X")):
            with self.subTest(sequence=sequence):
                with self.assertRaisesRegex(
                    ValueError, f"detected: {invalid_base}"
                ):
                    validate_sequence(sequence)

    def test_rejects_lowercase_bases(self):
        with self.assertRaisesRegex(ValueError, "detected: a, c, g, t"):
            validate_sequence("acgt")

    def test_rejects_empty_sequence(self):
        with self.assertRaisesRegex(ValueError, "empty"):
            validate_sequence("")

    def test_rejects_invalid_base_from_fasta_fixture(self):
        _, sequence = read_fasta(FIXTURES / "bad_base.fasta")
        with self.assertRaisesRegex(ValueError, "detected: N"):
            validate_sequence(sequence)


class TestReverseComplement(unittest.TestCase):
    def test_calculates_reverse_complement(self):
        self.assertEqual(reverse_complement("ATGC"), "GCAT")
        self.assertEqual(reverse_complement("AAAA"), "TTTT")
        self.assertEqual(reverse_complement("GGCC"), "GGCC")

    def test_empty_sequence_returns_empty_string(self):
        self.assertEqual(reverse_complement(""), "")

    def test_reverse_complement_twice_returns_original(self):
        sequence = "ATGCGATTACA"
        self.assertEqual(reverse_complement(reverse_complement(sequence)), sequence)

    def test_genome_reverse_complement_properties(self):
        _, sequence = read_fasta(GENOME)
        result = reverse_complement(sequence)

        self.assertEqual(len(result), len(sequence))
        self.assertEqual(result[-10:], "CTACATAAAC")
        self.assertEqual(reverse_complement(result), sequence)

        original_counts = count_bases(sequence)
        result_counts = count_bases(result)
        self.assertEqual(result_counts["A"], original_counts["T"])
        self.assertEqual(result_counts["C"], original_counts["G"])

    def test_rejects_unsupported_base(self):
        with self.assertRaisesRegex(ValueError, "Invalid nucleotide: N"):
            reverse_complement("ATGN")


class TestGCClassification(unittest.TestCase):
    def test_classifies_low_moderate_and_high_gc(self):
        self.assertEqual(classify_gc_content(25.0), "Low GC content")
        self.assertEqual(classify_gc_content(50.0), "Moderate GC content")
        self.assertEqual(classify_gc_content(75.0), "High GC content")

    def test_classifies_boundary_values(self):
        self.assertEqual(classify_gc_content(39.99), "Low GC content")
        self.assertEqual(classify_gc_content(40.0), "Moderate GC content")
        self.assertEqual(classify_gc_content(60.0), "Moderate GC content")
        self.assertEqual(classify_gc_content(60.01), "High GC content")

    def test_rejects_gc_outside_valid_range(self):
        for value in (101, -1):
            with self.subTest(value=value):
                with self.assertRaisesRegex(
                    ValueError, f"got {value}"
                ):
                    classify_gc_content(value)

    def test_classifies_genome_gc(self):
        _, sequence = read_fasta(GENOME)
        self.assertEqual(
            classify_gc_content(calculate_gc_content(sequence)),
            "Moderate GC content",
        )


class TestSequenceAnalysis(unittest.TestCase):
    def test_analyzes_small_sequence(self):
        result = analyse_sequence("AACG")

        self.assertEqual(result["length"], 4)
        self.assertEqual(result["base_counts"], {"A": 2, "G": 1, "C": 1, "T": 0})
        self.assertEqual(result["base_percentages"]["A"], 50)
        self.assertEqual(result["gc_content"], 50)
        self.assertEqual(result["at_content"], 50)
        self.assertEqual(result["gc_class"], "Moderate GC content")

    def test_analyzes_all_gc_sequence(self):
        result = analyse_sequence("GGCC")

        self.assertEqual(result["gc_content"], 100)
        self.assertEqual(result["at_content"], 0)
        self.assertEqual(result["gc_class"], "High GC content")

    def test_analyzes_genome(self):
        _, sequence = read_fasta(GENOME)
        result = analyse_sequence(sequence)

        self.assertEqual(result["length"], 16570)
        self.assertAlmostEqual(result["gc_content"], 44.41, places=2)
        self.assertEqual(result["gc_class"], "Moderate GC content")
        self.assertAlmostEqual(
            sum(result["base_percentages"].values()), 100, places=6
        )
        self.assertEqual(sum(result["base_counts"].values()), result["length"])

    def test_empty_sequence_raises_value_error(self):
        with self.assertRaisesRegex(ValueError, "empty sequence"):
            analyse_sequence("")


class TestReportGeneration(unittest.TestCase):
    def test_generates_report_for_small_sequence(self):
        report = generate_report("test header", analyse_sequence("AACG"))

        self.assertIn("Header : test header", report)
        self.assertIn("Length : 4 bp", report)
        self.assertIn(" A : 2 (50.00%)", report)
        self.assertIn(" T : 0 (0.00%)", report)
        self.assertIn("GC content : 50.00%", report)
        self.assertIn("AT content : 50.00%", report)
        self.assertIn("GC class   : Moderate GC content", report)

    def test_generates_report_for_genome(self):
        header, sequence = read_fasta(GENOME)
        report = generate_report(header, analyse_sequence(sequence))

        self.assertIn("Length : 16,570 bp", report)
        self.assertIn("GC content : 44.41%", report)
        self.assertIn("GC class   : Moderate GC content", report)

    def test_report_contains_classification_note(self):
        report = generate_report("test header", analyse_sequence("AACG"))

        self.assertTrue(report.startswith("=" * 30))
        self.assertTrue(report.endswith("convention."))
        self.assertIn("40% / 60%", report)


if __name__ == "__main__":
    unittest.main()
