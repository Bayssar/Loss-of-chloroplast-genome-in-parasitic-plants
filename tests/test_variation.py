"""Unit tests for plastome/variation.py (base-by-base gene comparison).

Run from the project folder:   python -m unittest discover tests -v
"""

import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from plastome import plots, report, variation                    # noqa: E402
from tests.make_test_data import (ACCD_DNA, RRN23_DNA, mutate,    # noqa: E402
                                  write_variation_test_data)

REFERENCE = "Test autotroph"


class CompareToReferenceTests(unittest.TestCase):
    """Direct tests of the alignment bookkeeping with tiny sequences."""

    def test_identical_sequences(self):
        result = variation.compare_to_reference("ACGTACGTAC", "ACGTACGTAC")
        self.assertEqual(result.mismatches, 0)
        self.assertEqual(result.deleted_bases, 0)
        self.assertEqual(result.insertions, [])
        self.assertAlmostEqual(result.identity, 100.0)

    def test_one_mismatch_is_found_at_the_right_position(self):
        reference = ACCD_DNA[:60]
        other = mutate(reference, {20: "A" if reference[20] != "A" else "C"})
        result = variation.compare_to_reference(reference, other)
        self.assertEqual(result.positions(variation.MISMATCH), [21])   # 1-based
        self.assertAlmostEqual(result.identity, 100 * 59 / 60)

    def test_deletion_is_a_gap_in_the_other_sequence(self):
        reference = ACCD_DNA[:60]
        result = variation.compare_to_reference(reference,
                                                mutate(reference, delete=(30, 33)))
        self.assertEqual(result.deleted_bases, 3)
        self.assertEqual(result.mismatches, 0)
        self.assertEqual(result.inserted_bases, 0)

    def test_insertion_is_counted_separately(self):
        reference = ACCD_DNA[:60]
        result = variation.compare_to_reference(reference,
                                                mutate(reference, insert=(30, "TTTT")))
        self.assertEqual(result.inserted_bases, 4)
        self.assertEqual(len(result.insertions), 1)
        self.assertEqual(result.deleted_bases, 0)
        self.assertEqual(result.mismatches, 0)

    def test_counts_add_up_to_reference_length(self):
        reference = ACCD_DNA[:100]
        other = mutate(reference, {5: "A" if reference[5] != "A" else "C"},
                       delete=(40, 45))
        result = variation.compare_to_reference(reference, other)
        self.assertEqual(result.matches + result.mismatches + result.deleted_bases,
                         len(reference))

    def test_window_identity_has_one_value_per_position(self):
        reference = ACCD_DNA[:100]
        result = variation.compare_to_reference(reference, reference)
        values = result.window_identity(20)
        self.assertEqual(len(values), 100)
        self.assertTrue(all(abs(value - 100) < 1e-9 for value in values))

    def test_canonical_rrna_name(self):
        for spelling in ("rrn16", "rrn16S", "RRN16S"):
            self.assertEqual(variation.canonical_name(spelling), "rrn16")
        self.assertEqual(variation.canonical_name("rrn4.5S"), "rrn4.5")
        self.assertEqual(variation.canonical_name("accD"), "accD")


class GeneFileTests(unittest.TestCase):
    """Whole path: GenBank file -> gene DNA -> comparison -> report and figure."""

    @classmethod
    def setUpClass(cls):
        cls.folder = tempfile.mkdtemp()
        cls.paths = write_variation_test_data(cls.folder)

    def test_cds_is_read_in_coding_direction_even_on_minus_strand(self):
        sequence, status = variation.gene_sequence(
            self.paths["Test mild parasite"], "accD")
        self.assertEqual(status, "functional")
        self.assertEqual(len(sequence), len(ACCD_DNA))

    def test_rrna_found_by_product_and_by_rrn23S_spelling(self):
        for gene in ("rrn16", "rrn23"):
            sequence, status = variation.gene_sequence(self.paths[REFERENCE], gene)
            self.assertEqual(status, "functional")
        self.assertEqual(sequence, RRN23_DNA)

    def test_pseudogene_status_is_reported(self):
        sequence, status = variation.gene_sequence(
            self.paths["Test strong parasite"], "accD")
        self.assertEqual(status, "pseudogene")
        self.assertEqual(len(sequence), len(ACCD_DNA) - 1)

    def test_missing_gene_is_absent(self):
        sequence, status = variation.gene_sequence(self.paths[REFERENCE], "ndhA")
        self.assertIsNone(sequence)
        self.assertEqual(status, "absent")

    def test_known_mutations_are_recovered(self):
        _, _, rows = variation.analyse_gene(self.paths, "accD", REFERENCE)
        mild = next(r for r in rows if r.species == "Test mild parasite")
        self.assertEqual(mild.comparison.positions(variation.MISMATCH), [11, 201])
        self.assertEqual(mild.comparison.deleted_bases, 0)

    def test_known_deletion_in_rrn23(self):
        _, _, rows = variation.analyse_gene(self.paths, "rrn23", REFERENCE)
        mild = next(r for r in rows if r.species == "Test mild parasite")
        self.assertEqual(mild.comparison.deleted_bases, 3)
        self.assertEqual(mild.comparison.mismatches, 0)

    def test_pseudogene_is_still_compared(self):
        _, _, rows = variation.analyse_gene(self.paths, "accD", REFERENCE)
        strong = next(r for r in rows if r.species == "Test strong parasite")
        self.assertEqual(strong.status, "pseudogene")
        self.assertEqual(strong.comparison.deleted_bases, 1)

    def test_reports_and_figure_are_written(self):
        rows = []
        for gene in ("accD", "rrn16", "rrn23"):
            _, _, gene_rows = variation.analyse_gene(self.paths, gene, REFERENCE)
            rows.extend(gene_rows)
        summary, positions = report.write_variation_tables(rows, REFERENCE, self.folder)
        with open(summary) as handle:
            self.assertEqual(len(handle.readlines()), 1 + len(rows))
        with open(positions) as handle:
            text = handle.read()
        self.assertIn("accD\tTest mild parasite\t11\tmismatch", text)
        figure = plots.plot_variation("accD", REFERENCE,
                                      [r for r in rows if r.gene == "accD"],
                                      self.folder, window=30)
        self.assertTrue(os.path.getsize(figure) > 1000)


if __name__ == "__main__":
    unittest.main(verbosity=2)
