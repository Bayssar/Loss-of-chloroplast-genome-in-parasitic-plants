"""Machine learning on plastid gene content: parasite or autotroph?

Question: can a model tell a parasitic plant from a photosynthetic one by
looking only at WHICH plastid genes are still present? And which genes does
it rely on? (Biology says: the ndh genes should matter most.)

The recipe is the same five steps as in the machine learning lecture:

    1. data      a table: one row per species, one column per gene,
                 1 = gene present, 0 = gene absent / only a pseudogene
    2. split     training set / test set (train_test_split)
    3. train     DecisionTreeClassifier, RandomForestClassifier (fit)
    4. evaluate  accuracy, recall, confusion matrix on unseen species
    5. use       feature importance, predict_proba, PCA and K-means

Label: 1 = parasite (the class we must not miss), 0 = autotroph.
"""

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import accuracy_score, confusion_matrix, precision_score, recall_score
from sklearn.model_selection import StratifiedKFold, cross_validate, train_test_split
from sklearn.tree import DecisionTreeClassifier

AUTOTROPH, PARASITE = 0, 1
LABEL_NAMES = ("autotroph", "parasite")


def gene_table(plastomes, lifestyles, min_genes=30):
    """Build X (species x genes, 0/1) and y (0 = autotroph, 1 = parasite).

    Records with fewer than `min_genes` genes are dropped: they are almost
    certainly a wrong NCBI hit (a partial sequence, not a whole plastome).
    Genes that every species has (or none has) carry no information and are
    removed. Returns X, y and the list of dropped species.
    """
    kept = {name: p for name, p in plastomes.items()
            if name in lifestyles and len(p.genes) >= min_genes}
    dropped = sorted(set(plastomes) - set(kept))
    if not kept:
        raise ValueError("no usable plastomes for the machine learning step")

    genes = sorted(set().union(*(p.genes for p in kept.values())))
    table = pd.DataFrame([[int(gene in p.genes) for gene in genes]
                          for p in kept.values()],
                         index=list(kept), columns=genes)
    table = table.loc[:, table.nunique() > 1]
    labels = pd.Series([PARASITE if lifestyles[name] == "parasite" else AUTOTROPH
                        for name in kept], index=list(kept), name="parasite")
    return table, labels, dropped


def genus_of(species_names):
    """First word of every species name: 'Cuscuta gronovii' -> 'Cuscuta'."""
    return np.array([name.split()[0] for name in species_names])


def split_data(X, y, test_size=0.3, seed=42):
    """Training / test split, with the same autotroph:parasite ratio in both."""
    return train_test_split(X, y, test_size=test_size, random_state=seed, stratify=y)


def make_tree(max_depth=2, seed=42):
    """A small decision tree: it stays readable (a few if-else rules)."""
    return DecisionTreeClassifier(max_depth=max_depth, random_state=seed)


def make_forest(trees=100, seed=42):
    """A random forest: many trees vote, the majority wins."""
    return RandomForestClassifier(n_estimators=trees, random_state=seed)


def evaluate(model, X_test, y_test):
    """Score a trained model on species it has never seen."""
    predicted = model.predict(X_test)
    return {
        "accuracy": accuracy_score(y_test, predicted),
        "recall": recall_score(y_test, predicted, zero_division=0),
        "precision": precision_score(y_test, predicted, zero_division=0),
        "confusion": confusion_matrix(y_test, predicted, labels=[AUTOTROPH, PARASITE]),
    }


def cross_check(make_model, X, y, folds=5, seed=42):
    """Repeat train/test several times (stratified k-fold) for a steadier score.

    With only a few dozen species one 70/30 split is a coin toss, so we also
    report the mean over `folds` different splits. Returns None if a class
    has too few species for cross-validation.
    """
    folds = min(folds, int(y.value_counts().min()))
    if folds < 2:
        return None
    splitter = StratifiedKFold(n_splits=folds, shuffle=True, random_state=seed)
    scores = cross_validate(make_model(), X, y, cv=splitter,
                            scoring=("accuracy", "recall"))
    return {"folds": folds,
            "accuracy_mean": scores["test_accuracy"].mean(),
            "accuracy_std": scores["test_accuracy"].std(),
            "recall_mean": scores["test_recall"].mean()}


def leave_one_genus_out(make_model, X, y):
    """Hide one whole genus, train on the rest, predict the hidden genus.

    Closely related species have similar plastomes, so a normal split can be
    too easy: a Cuscuta in the test set has Cuscuta cousins in the training
    set. Hiding the entire genus asks the harder question: does the model
    also recognise a lineage it has never seen?
    Returns one row per genus: genus, true class, species, number correct.
    """
    genera = genus_of(X.index)
    rows = []
    for genus in sorted(set(genera)):
        hidden = genera == genus
        train_y = y[~hidden]
        if train_y.nunique() < 2:
            continue
        model = make_model().fit(X[~hidden], train_y)
        predicted = model.predict(X[hidden])
        truth = y[hidden]
        rows.append({
            "genus": genus,
            "class": LABEL_NAMES[int(truth.iloc[0])],
            "species": int(hidden.sum()),
            "correct": int((predicted == truth.values).sum()),
        })
    return rows


def top_features(model, X, count=10):
    """Genes the model relied on most, as a sorted Series (sums to 1 in total)."""
    importance = pd.Series(model.feature_importances_, index=X.columns)
    return importance.sort_values(ascending=False).head(count)


def pca_coordinates(X, seed=42):
    """Squeeze the gene table to 2 numbers per species (PCA).

    Returns a DataFrame with columns PC1 and PC2 and the share of the
    variation each component explains.
    """
    pca = PCA(n_components=2, random_state=seed)
    coordinates = pd.DataFrame(pca.fit_transform(X), index=X.index,
                               columns=["PC1", "PC2"])
    return coordinates, pca.explained_variance_ratio_


def kmeans_agreement(coordinates, y, seed=42):
    """Cluster the species WITHOUT labels, then compare with the true labels.

    K-means never sees y. Returns the cluster of each species and the share of
    species whose cluster matches their lifestyle (cluster numbers are
    arbitrary, so the better of the two possible matchings is used).
    """
    clusters = KMeans(n_clusters=2, n_init=10, random_state=seed).fit_predict(coordinates)
    same = float((clusters == y.values).mean())
    return clusters, max(same, 1 - same)
