import unittest

import pandas as pd

from plastome.ml_plots import group_close_points, group_label


class TestMlPlots(unittest.TestCase):
    def test_close_points_are_grouped(self):
        coords = pd.DataFrame(
            {"PC1": [0.0, 0.01, 5.0, 10.0], "PC2": [0.0, 0.01, 5.0, 10.0]},
            index=["Cuscuta a", "Cuscuta b", "Zea mays", "Oryza sativa"])
        y = {"Cuscuta a": 1, "Cuscuta b": 1, "Zea mays": 0, "Oryza sativa": 0}
        groups = group_close_points(coords, y)
        self.assertEqual(len(groups), 3)
        self.assertEqual(sorted(len(g["names"]) for g in groups), [1, 1, 2])

    def test_different_classes_are_not_merged(self):
        coords = pd.DataFrame({"PC1": [0.0, 0.0, 9.0], "PC2": [0.0, 0.0, 9.0]},
                              index=["Cuscuta a", "Zea mays", "Oryza sativa"])
        y = {"Cuscuta a": 1, "Zea mays": 0, "Oryza sativa": 0}
        self.assertEqual(len(group_close_points(coords, y)), 3)

    def test_group_label(self):
        self.assertEqual(group_label(["Cuscuta gronovii"]), "C. gronovii")
        self.assertEqual(group_label(["Cuscuta a", "Cuscuta b", "Cuscuta c"]),
                         "Cuscuta x3")


if __name__ == "__main__":
    unittest.main()
