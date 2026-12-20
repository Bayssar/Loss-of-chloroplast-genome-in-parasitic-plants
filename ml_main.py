"""BME355 final project - machine learning part.

Question: can a model tell a parasitic plant from a photosynthetic one using
only the list of genes in its plastome? Which genes matter most?

    python ml_main.py              download the plastomes (cached) and run
    python ml_main.py --offline    use only the files already in data/
    python ml_main.py --help       all options

Needs scikit-learn and pandas:   pip install -r requirements.txt
Species that NCBI cannot find are simply skipped, so the list can be edited.
"""

import argparse
import os
import sys

import pandas as pd

from plastome import download, ml, ml_plots, parse

# species -> lifestyle. Parasites: Cuscuta (dodder), Orobanchaceae, mistletoes.
# Autotrophs: close relatives of the parasites first, then other flowering plants.
ML_SPECIES = {
    # parasites
    "Cuscuta gronovii": "parasite", "Cuscuta reflexa": "parasite",
    "Cuscuta campestris": "parasite", "Cuscuta exaltata": "parasite",
    "Cuscuta obtusiflora": "parasite", "Cuscuta japonica": "parasite",
    "Cuscuta epithymum": "parasite",
    "Striga hermonthica": "parasite", "Striga asiatica": "parasite",
    "Epifagus virginiana": "parasite", "Aeginetia indica": "parasite",
    "Cistanche deserticola": "parasite", "Lathraea squamaria": "parasite",
    "Viscum album": "parasite", "Santalum album": "parasite",
    # autotrophs: Convolvulaceae (Cuscuta's family), Solanales, Lamiales, others
    "Ipomoea purpurea": "autotroph", "Ipomoea batatas": "autotroph",
    "Ipomoea nil": "autotroph", "Convolvulus arvensis": "autotroph",
    "Nicotiana tabacum": "autotroph", "Nicotiana sylvestris": "autotroph",
    "Solanum lycopersicum": "autotroph", "Solanum tuberosum": "autotroph",
    "Capsicum annuum": "autotroph", "Atropa belladonna": "autotroph",
    "Datura stramonium": "autotroph",
    "Sesamum indicum": "autotroph", "Olea europaea": "autotroph",
    "Antirrhinum majus": "autotroph", "Salvia miltiorrhiza": "autotroph",
    "Arabidopsis thaliana": "autotroph", "Vitis vinifera": "autotroph",
    "Glycine max": "autotroph", "Populus trichocarpa": "autotroph",
    "Coffea arabica": "autotroph", "Lactuca sativa": "autotroph",
    "Oryza sativa": "autotroph", "Zea mays": "autotroph",
}

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
SEED = 42


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--offline", action="store_true",
                        help="do not contact NCBI, use the files in the data folder")
    parser.add_argument("--data-dir", default=os.path.join(BASE_DIR, "data"))
    parser.add_argument("--results-dir", default=os.path.join(BASE_DIR, "results", "ml"))
    return parser.parse_args()


def get_paths(args):
    if not args.offline:
        return download.fetch_many(list(ML_SPECIES), args.data_dir)
    paths = {}
    for species in ML_SPECIES:
        path = download.cache_path(species, args.data_dir)
        if os.path.exists(path):
            paths[species] = path
    print(f"  {len(paths)} of {len(ML_SPECIES)} files found in {args.data_dir}")
    return paths


def print_evaluation(title, scores):
    confusion = scores["confusion"]
    print(f"  {title}")
    print(f"    accuracy : {scores['accuracy'] * 100:.1f}%   "
          f"recall (parasites found): {scores['recall'] * 100:.1f}%   "
          f"precision: {scores['precision'] * 100:.1f}%")
    print(f"    confusion matrix  [[autotroph right, autotroph->parasite], "
          f"[parasite->autotroph, parasite right]] = {confusion.tolist()}")


def main():
    args = parse_arguments()
    os.makedirs(args.results_dir, exist_ok=True)
    rel = lambda path: os.path.relpath(path, BASE_DIR)      # noqa: E731

    print("=" * 70)
    print("BME355 final project - machine learning: parasite or autotroph?")
    print("=" * 70)

    print("\n1) Data: plastid gene content of many species")
    paths = get_paths(args)
    plastomes = parse.read_many(paths)
    try:
        X, y, dropped = ml.gene_table(plastomes, ML_SPECIES)
    except ValueError as error:
        print(f"  {error}")
        return 1
    if dropped:
        print("  dropped (too few genes, probably a wrong record): " + ", ".join(dropped))
    counts = y.value_counts()
    n_auto, n_par = int(counts.get(0, 0)), int(counts.get(1, 0))
    print(f"  {len(X)} species: {n_auto} autotrophs, {n_par} parasites; "
          f"{X.shape[1]} informative genes")
    if min(n_auto, n_par) < 4:
        print("  Too few species in one class for a meaningful model. "
              "Run once without --offline while you have internet access.")
        return 1
    table = X.copy()
    table.insert(0, "parasite", y)
    table.to_csv(os.path.join(args.results_dir, "ml_gene_table.tsv"), sep="\t")

    print("\n2) Split: 70% training species, 30% test species")
    X_train, X_test, y_train, y_test = ml.split_data(X, y, seed=SEED)
    print(f"  {len(X_train)} training species, {len(X_test)} test species")

    print("\n3) Decision tree (max_depth=2): the rules it wrote itself")
    from sklearn.tree import export_text
    tree = ml.make_tree(seed=SEED).fit(X_train, y_train)
    print(export_text(tree, feature_names=list(X.columns)))
    tree_scores = ml.evaluate(tree, X_test, y_test)
    print_evaluation("Decision tree on the test species:", tree_scores)

    print("\n4) Random forest (100 trees)")
    forest = ml.make_forest(seed=SEED).fit(X_train, y_train)
    forest_scores = ml.evaluate(forest, X_test, y_test)
    print_evaluation("Random forest on the test species:", forest_scores)
    steadier = ml.cross_check(lambda: ml.make_forest(seed=SEED), X, y, seed=SEED)
    if steadier:
        print(f"  {steadier['folds']}-fold cross-validation: accuracy "
              f"{steadier['accuracy_mean'] * 100:.1f}% (+/- "
              f"{steadier['accuracy_std'] * 100:.1f}), recall "
              f"{steadier['recall_mean'] * 100:.1f}%")

    print("\n5) Which genes does the forest rely on?")
    important = ml.top_features(forest, X, 10)
    for gene, value in important.items():
        print(f"  {gene:<8} {value:.3f}  {'#' * int(round(value * 80))}")
    important.to_csv(os.path.join(args.results_dir, "ml_feature_importance.tsv"),
                     sep="\t", header=["importance"])

    print("\n6) Harder test: hide a whole genus, train on the rest")
    rows = ml.leave_one_genus_out(lambda: ml.make_forest(seed=SEED), X, y)
    holdout = pd.DataFrame(rows)
    for row in rows:
        if row["species"] > 1 or row["class"] == "parasite":
            print(f"  {row['genus']:<14} ({row['class']:<9}) "
                  f"{row['correct']}/{row['species']} species recognised")
    total_right, total = int(holdout["correct"].sum()), int(holdout["species"].sum())
    print(f"  all genera together: {total_right}/{total} species "
          f"({100 * total_right / total:.1f}%) predicted correctly")
    holdout.to_csv(os.path.join(args.results_dir, "ml_hold_out_genus.tsv"),
                   sep="\t", index=False)

    print("\n7) Without labels: PCA + K-means")
    coordinates, explained = ml.pca_coordinates(X, seed=SEED)
    clusters, agreement = ml.kmeans_agreement(coordinates, y, seed=SEED)
    print(f"  PC1 and PC2 explain {100 * explained.sum():.0f}% of the variation")
    print(f"  K-means (never saw the labels) groups {agreement * 100:.0f}% "
          f"of the species like their real lifestyle")

    print("\n8) Figures")
    made = [
        ml_plots.plot_pca(coordinates, y, explained, args.results_dir),
        ml_plots.plot_confusion(forest_scores["confusion"],
                                "Random forest, test species", args.results_dir,
                                "ml_confusion_forest.png"),
        ml_plots.plot_confusion(tree_scores["confusion"],
                                "Decision tree, test species", args.results_dir,
                                "ml_confusion_tree.png"),
        ml_plots.plot_importance(important, args.results_dir),
        ml_plots.plot_decision_tree(tree, X.columns, args.results_dir),
    ]
    for path in made:
        print("  saved", rel(path))
    print(f"\nDone. Tables and figures are in '{rel(args.results_dir)}'.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
