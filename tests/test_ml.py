"""Unit tests for plastome/ml.py (machine learning on gene content).

Run from the project folder:   python -m unittest discover tests -v
Uses artificial plastomes in which parasites have lost the ndh genes.
"""

import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from plastome import ml, ml_plots, parse                       # noqa: E402
from tests.make_test_data import write_ml_test_data            # noqa: E402

# 24 autotrophs (8 genera) and 12 parasites (3 genera)
LIFESTYLES = {}
for genus in "ABCDEFGH":
    for number in range(3):
        LIFESTYLES[f"Aut{genus} sp{number}"] = "autotroph"
for genus in "XYZ":
    for number in range(4):
        LIFESTYLES[f"Par{genus} sp{number}"] = "parasite"


class MachineLearningTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.folder = tempfile.mkdtemp()
        paths = write_ml_test_data(cls.folder, LIFESTYLES)
        cls.plastomes = parse.read_many(paths)
        cls.X, cls.y, cls.dropped = ml.gene_table(cls.plastomes, LIFESTYLES)

    def test_table_shape_and_labels(self):
        self.assertEqual(len(self.X), 36)
        self.assertEqual(int(self.y.sum()), 12)
        self.assertEqual(self.dropped, [])
        self.assertTrue(set(self.X.values.ravel()) <= {0, 1})

    def test_constant_genes_are_removed(self):
        self.assertTrue((self.X.nunique() > 1).all())

    def test_records_with_too_few_genes_are_dropped(self):
        broken = dict(self.plastomes)
        broken["AutA sp0"] = parse.Plastome("AutA sp0", "X", 100, 40.0, genes={"rbcL"})
        _, _, dropped = ml.gene_table(broken, LIFESTYLES)
        self.assertEqual(dropped, ["AutA sp0"])

    def test_split_keeps_both_classes_in_both_sets(self):
        X_train, X_test, y_train, y_test = ml.split_data(self.X, self.y)
        self.assertEqual(len(X_train) + len(X_test), 36)
        self.assertEqual(set(y_train), {0, 1})
        self.assertEqual(set(y_test), {0, 1})

    def test_tree_picks_an_ndh_gene_first(self):
        X_train, X_test, y_train, y_test = ml.split_data(self.X, self.y)
        tree = ml.make_tree().fit(X_train, y_train)
        first_gene = self.X.columns[tree.tree_.feature[0]]
        self.assertTrue(first_gene.startswith("ndh"))

    def test_forest_scores_high_and_confusion_adds_up(self):
        X_train, X_test, y_train, y_test = ml.split_data(self.X, self.y)
        forest = ml.make_forest().fit(X_train, y_train)
        scores = ml.evaluate(forest, X_test, y_test)
        self.assertGreaterEqual(scores["accuracy"], 0.9)
        self.assertEqual(scores["confusion"].sum(), len(X_test))

    def test_important_genes_are_ndh_genes(self):
        forest = ml.make_forest().fit(self.X, self.y)
        top = ml.top_features(forest, self.X, 5)
        self.assertTrue(all(gene.startswith("ndh") for gene in top.index[:3]))
        self.assertLessEqual(top.sum(), 1.0 + 1e-9)

    def test_cross_check(self):
        result = ml.cross_check(ml.make_forest, self.X, self.y)
        self.assertEqual(result["folds"], 5)
        self.assertGreaterEqual(result["accuracy_mean"], 0.85)

    def test_cross_check_returns_none_for_tiny_class(self):
        y = self.y.copy()
        y[:] = 0
        y.iloc[0] = 1
        self.assertIsNone(ml.cross_check(ml.make_forest, self.X, y))

    def test_leave_one_genus_out_covers_every_species(self):
        rows = ml.leave_one_genus_out(ml.make_forest, self.X, self.y)
        self.assertEqual(sum(row["species"] for row in rows), 36)
        parasites = [row for row in rows if row["class"] == "parasite"]
        self.assertEqual(len(parasites), 3)
        self.assertGreaterEqual(sum(r["correct"] for r in parasites), 10)

    def test_genus_of(self):
        self.assertEqual(list(ml.genus_of(["Cuscuta gronovii", "Zea mays"])),
                         ["Cuscuta", "Zea"])

    def test_pca_and_kmeans(self):
        coordinates, explained = ml.pca_coordinates(self.X)
        self.assertEqual(coordinates.shape, (36, 2))
        self.assertLessEqual(explained.sum(), 1.0)
        clusters, agreement = ml.kmeans_agreement(coordinates, self.y)
        self.assertEqual(len(clusters), 36)
        self.assertGreaterEqual(agreement, 0.8)

    def test_figures_are_written(self):
        X_train, X_test, y_train, y_test = ml.split_data(self.X, self.y)
        tree = ml.make_tree().fit(X_train, y_train)
        scores = ml.evaluate(tree, X_test, y_test)
        coordinates, explained = ml.pca_coordinates(self.X)
        forest = ml.make_forest().fit(self.X, self.y)
        for path in (
            ml_plots.plot_pca(coordinates, self.y, explained, self.folder),
            ml_plots.plot_confusion(scores["confusion"], "t", self.folder, "c.png"),
            ml_plots.plot_importance(ml.top_features(forest, self.X), self.folder),
            ml_plots.plot_decision_tree(tree, self.X.columns, self.folder),
        ):
            self.assertGreater(os.path.getsize(path), 1000)


if __name__ == "__main__":
    unittest.main(verbosity=2)
