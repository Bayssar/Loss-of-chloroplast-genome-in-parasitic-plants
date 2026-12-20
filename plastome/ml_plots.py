"""Figures for the machine learning step (saved as PNG files)."""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt          # noqa: E402
from matplotlib.text import Text         # noqa: E402
from sklearn.tree import plot_tree       # noqa: E402

from .ml import LABEL_NAMES                              # noqa: E402
from .plots import AUTOTROPH_COLOR, PARASITE_COLOR       # noqa: E402


def _short(name):
    """'Cuscuta gronovii' -> 'C. gronovii' (short labels for crowded plots)."""
    parts = name.split()
    return parts[0][0] + ". " + " ".join(parts[1:]) if len(parts) > 1 else name


def _save(figure, out_dir, file_name):
    path = os.path.join(out_dir, file_name)
    figure.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(figure)
    return path


def group_close_points(coordinates, y, radius=0.05):
    """Group species of the same class whose PCA points almost overlap.

    Distances are measured in "fractions of the plot size", so radius=0.05
    means: closer than 5% of the axis ranges. Returns a list of dicts with the
    class label, the species names and the centre of each group.
    """
    x_range = float(coordinates["PC1"].max() - coordinates["PC1"].min()) or 1.0
    y_range = float(coordinates["PC2"].max() - coordinates["PC2"].min()) or 1.0
    groups = []
    for name, row in coordinates.iterrows():
        label = int(y[name])
        for group in groups:
            if group["label"] != label:
                continue
            dx = (row["PC1"] - group["x"]) / x_range
            dy = (row["PC2"] - group["y"]) / y_range
            if (dx * dx + dy * dy) ** 0.5 < radius:
                group["names"].append(name)
                count = len(group["names"])        # keep the centre of the group
                group["x"] += (row["PC1"] - group["x"]) / count
                group["y"] += (row["PC2"] - group["y"]) / count
                break
        else:
            groups.append({"label": label, "names": [name],
                           "x": float(row["PC1"]), "y": float(row["PC2"])})
    return groups


def group_label(names):
    """Text for one group, one line per genus.

    ['Cuscuta gronovii'] -> 'C. gronovii'; three Cuscuta and one Viscum ->
    'Viscum album' + 'Cuscuta x3'. More than four lines become 'n species'.
    """
    by_genus = {}
    for name in names:
        by_genus.setdefault(name.split()[0], []).append(name)
    lines = [_short(members[0]) if len(members) == 1 else f"{genus} x{len(members)}"
             for genus, members in by_genus.items()]
    return "\n".join(lines) if len(lines) <= 4 else f"{len(names)} species"


def plot_pca(coordinates, y, explained, out_dir):
    """Every species as a point; colour = true lifestyle.

    Parasites are always named. Autotrophs are named only when they stand
    alone or in a pair; a crowd of autotroph dots is left unlabelled, because
    the names would just pile up on top of each other.
    """
    figure, axis = plt.subplots(figsize=(9, 6.5))
    for label, color in ((0, AUTOTROPH_COLOR), (1, PARASITE_COLOR)):
        chosen = (y == label).values
        axis.scatter(coordinates.loc[chosen, "PC1"], coordinates.loc[chosen, "PC2"],
                     s=60, color=color, edgecolor="white", zorder=3,
                     label=f"{LABEL_NAMES[label]} ({int(chosen.sum())})")

    axis.margins(0.12)                           # room for the labels at the edges
    groups = group_close_points(coordinates, y)
    wanted = [g for g in groups if g["label"] == 1 or len(g["names"]) <= 2]
    wanted.sort(key=lambda g: (g["label"] == 0, g["x"]))     # parasites first

    # try several text positions around each group; keep the first that does
    # not cover a label that is already placed
    offsets = [(28, 16), (-28, 16), (28, -16), (-28, -16), (0, 26), (0, -26),
               (52, 0), (-52, 0), (50, 34), (-50, 34), (50, -34), (-50, -34),
               (80, 18), (-80, 18), (80, -18), (-80, -18)]
    figure.canvas.draw()
    renderer = figure.canvas.get_renderer()
    axes_box = axis.get_window_extent(renderer)
    points = axis.transData.transform(coordinates[["PC1", "PC2"]].values)
    placed = []
    for group in wanted:
        color = PARASITE_COLOR if group["label"] == 1 else AUTOTROPH_COLOR
        for dx, dy in offsets:
            note = axis.annotate(
                group_label(group["names"]), (group["x"], group["y"]),
                xytext=(dx, dy), textcoords="offset points", fontsize=8,
                ha="center", va="center", color="black", zorder=4,
                bbox={"boxstyle": "round,pad=0.2", "fc": "white", "ec": color,
                      "lw": 0.8, "alpha": 0.9},
                arrowprops={"arrowstyle": "-", "color": color, "lw": 0.8})
            # size of the text box only (an Annotation's own extent also
            # contains the arrow, which would block every neighbour)
            note.update_positions(renderer)
            box = Text.get_window_extent(note, renderer).expanded(1.1, 1.2)
            inside = (axes_box.x0 <= box.x0 and box.x1 <= axes_box.x1
                      and axes_box.y0 <= box.y0 and box.y1 <= axes_box.y1)
            covers_point = any(box.x0 - 9 <= px <= box.x1 + 9 and box.y0 - 9 <= py <= box.y1 + 9
                               for px, py in points)    # 9 px = marker radius
            if inside and not covers_point and not any(box.overlaps(o) for o in placed):
                placed.append(box)
                break
            note.remove()
        else:                                    # nothing free: use the first spot
            axis.annotate(group_label(group["names"]), (group["x"], group["y"]),
                          xytext=offsets[0], textcoords="offset points", fontsize=8,
                          ha="center", va="center", zorder=4,
                          arrowprops={"arrowstyle": "-", "color": color, "lw": 0.8})

    axis.set_xlabel(f"PC1 ({explained[0] * 100:.0f}% of the variation)")
    axis.set_ylabel(f"PC2 ({explained[1] * 100:.0f}% of the variation)")
    axis.set_title("Plastid gene content of each species (PCA)")
    axis.grid(alpha=0.3)
    axis.legend(loc="lower left")
    return _save(figure, out_dir, "ml_pca.png")


def plot_confusion(confusion, title, out_dir, file_name):
    """Confusion matrix: rows = truth, columns = model prediction."""
    figure, axis = plt.subplots(figsize=(4.2, 3.8))
    axis.imshow(confusion, cmap="Blues")
    axis.set_xticks([0, 1])
    axis.set_xticklabels(LABEL_NAMES)
    axis.set_yticks([0, 1])
    axis.set_yticklabels(LABEL_NAMES)
    axis.set_xlabel("model says")
    axis.set_ylabel("truth")
    for i in range(2):
        for j in range(2):
            axis.text(j, i, int(confusion[i][j]), ha="center", va="center",
                      fontsize=16,
                      color="white" if confusion[i][j] > confusion.max() / 2 else "black")
    axis.set_title(title, fontsize=10)
    return _save(figure, out_dir, file_name)


def plot_importance(importance, out_dir):
    """Horizontal bars: which genes the random forest looked at."""
    figure, axis = plt.subplots(figsize=(6, 4))
    importance.sort_values().plot.barh(ax=axis, color=PARASITE_COLOR)
    axis.set_xlabel("feature importance (all genes together = 1)")
    axis.set_title("Genes the random forest relies on")
    return _save(figure, out_dir, "ml_feature_importance.png")


def plot_decision_tree(model, feature_names, out_dir):
    """The decision tree drawn as a flow chart of if-else questions."""
    figure, axis = plt.subplots(figsize=(9, 5))
    plot_tree(model, feature_names=list(feature_names),
              class_names=list(LABEL_NAMES), filled=True, rounded=True,
              fontsize=9, ax=axis)
    axis.set_title("Decision tree: gene present (1) or absent (0)")
    return _save(figure, out_dir, "ml_decision_tree.png")
