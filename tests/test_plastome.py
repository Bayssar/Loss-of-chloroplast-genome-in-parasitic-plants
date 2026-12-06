"""Unit tests for the plastome package.

Run from the project folder:   python -m unittest discover tests -v

The tests use the artificial GenBank files from make_test_data.py, so they
work without an internet connection.
"""

import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from plastome import compare, parse                       # noqa: E402
from tests.make_test_data import write_test_data          # noqa: E402

TEST_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_tmp_data")


class PlastomeTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.paths = write_test_data(TEST_DIR)
        cls.plastomes = parse.read_many(cls.paths)
        cls.reference = cls.plastomes["Test autotroph"]

    def test_all_records_load(self):
        self.assertEqual(len(self.plastomes), 3)

    def test_gene_names_are_read(self):
        self.assertIn("rbcL", self.reference.genes)
        self.assertIn("ndhA", self.reference.genes)

    def test_len_gives_gene_count(self):
        self.assertEqual(len(self.reference), len(self.reference.genes))

    def test_gc_percent_in_range(self):
        self.assertGreater(self.reference.gc_percent, 0)
        self.assertLess(self.reference.gc_percent, 100)

    def test_ndh_filter(self):
        self.assertEqual(self.reference.ndh_genes(), ["ndhA", "ndhB", "ndhD", "ndhF"])
        self.assertEqual(self.plastomes["Test strong parasite"].ndh_genes(), [])

    def test_pseudogene_is_not_a_functional_gene(self):
        mild = self.plastomes["Test mild parasite"]
        self.assertNotIn("ndhD", mild.genes)
        self.assertEqual(mild.pseudogenes, {"ndhD"})

    def test_pseudogene_counts_as_lost(self):
        lost = compare.lost_genes(self.reference, self.plastomes["Test mild parasite"])
        self.assertIn("ndhD", lost)

    def test_one_good_copy_keeps_the_gene_functional(self):
        # rpl2 has one working and one broken copy in the reference (like the IR)
        self.assertIn("rpl2", self.reference.genes)
        self.assertNotIn("rpl2", self.reference.pseudogenes)

    def test_clean_gene_name(self):
        self.assertEqual(parse.clean_gene_name("  ndhA "), "ndhA")
        self.assertEqual(parse.clean_gene_name("NDHA"), "ndhA")
        self.assertEqual(parse.clean_gene_name("RBCL"), "rbcL")

    def test_trna_spellings_are_unified(self):
        # The three styles found in the real NCBI records all give 'trnH'
        for spelling in ("trnH-GUG", "tRNA-His (GUG)", "trnH"):
            self.assertEqual(parse.clean_gene_name(spelling), "trnH")
        self.assertEqual(parse.clean_gene_name("tRNA-Ser(GCU)"), "trnS")
        self.assertEqual(parse.clean_gene_name("tRNA-fM (CAU)"), "trnfM")
        self.assertEqual(parse.clean_gene_name("tRNA-fMet (CAU)"), "trnfM")
        # 'trnA-UGC' (alanine) must not be mistaken for the older 'tRNA-' style
        self.assertEqual(parse.clean_gene_name("trnA-UGC"), "trnA")

    def test_rrna_name_from_product(self):
        self.assertEqual(parse.rrna_name_from_product("16S ribosomal RNA"), "rrn16")
        self.assertEqual(parse.rrna_name_from_product("4.5S ribosomal RNA"), "rrn4.5")
        self.assertIsNone(parse.rrna_name_from_product("hypothetical protein"))

    def test_lost_genes_increase_with_reduction(self):
        mild = compare.lost_genes(self.reference, self.plastomes["Test mild parasite"])
        strong = compare.lost_genes(self.reference,
                                    self.plastomes["Test strong parasite"])
        self.assertIn("ndhA", mild)
        self.assertLess(len(mild), len(strong))

    def test_shared_and_lost_add_up(self):
        other = self.plastomes["Test mild parasite"]
        lost = compare.lost_genes(self.reference, other)
        shared = compare.shared_genes(self.reference, other)
        self.assertEqual(len(lost) + len(shared), len(self.reference.genes))

    def test_jaccard_distance_of_identical_sets_is_zero(self):
        self.assertAlmostEqual(
            compare.jaccard_distance(self.reference, self.reference), 0.0)

    def test_jaccard_distance_grows_with_loss(self):
        mild = compare.jaccard_distance(self.reference,
                                        self.plastomes["Test mild parasite"])
        strong = compare.jaccard_distance(self.reference,
                                          self.plastomes["Test strong parasite"])
        self.assertLess(mild, strong)

    def test_percent_identity_of_same_sequence_is_100(self):
        identity, _ = compare.percent_identity("MVHLTPEEKSAVTALWGKV",
                                               "MVHLTPEEKSAVTALWGKV")
        self.assertAlmostEqual(identity, 100.0)

    def test_percent_identity_of_known_pair(self):
        # Lecture 9 homework: human vs mouse beta-globin fragment.
        # The two differ at positions 6, 7, 10, 13 and 14 -> 14 of 19 identical.
        identity, _ = compare.percent_identity("MVHLTPEEKSAVTALWGKV",
                                               "MVHLTDAEKAAVSCLWGKV")
        self.assertAlmostEqual(identity, 100 * 14 / 19, places=4)

    def test_family_counts(self):
        counts = compare.family_counts(self.reference)
        self.assertEqual(counts["ndh (NADH dehydrogenase)"], 4)
        self.assertEqual(counts["psb (photosystem II)"], 1)

    def test_tree_has_all_species(self):
        names, lower = compare.gene_content_distance_matrix(self.plastomes)
        tree = compare.build_tree(names, lower)
        leaves = {leaf.name for leaf in tree.get_terminals()}
        self.assertEqual(leaves, {n.replace(" ", "_") for n in names})


if __name__ == "__main__":
    unittest.main(verbosity=2)
