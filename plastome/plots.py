"""Figures for the presentation.

All functions save a PNG file and return its path, so main.py can print
where everything went. matplotlib is used in "Agg" mode, which writes files
without opening a window - handy when you run the script from a terminal.
"""

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt          # noqa: E402  (must come after use("Agg"))
from Bio import Phylo

AUTOTROPH_COLOR = "#2a9d8f"
PARASITE_COLOR = "#e76f51"


def _colors(names, lifestyles):
    return [AUTOTROPH_COLOR if lifestyles.get(n) == "autotroph" else PARASITE_COLOR
            for n in names]


def plot_size_and_genes(plastomes, lifestyles, out_dir):
    """Two bar charts: plastome size in kb and number of genes."""
    names = list(plastomes)
    short = [n.replace(" ", "\n") for n in names]
    colors = _colors(names, lifestyles)

    figure, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    axes[0].bar(short, [plastomes[n].length / 1000 for n in names], color=colors)
    axes[0].set_ylabel("Plastome size (kb)")
    axes[0].set_title("Genome size")
    axes[1].bar(short, [len(plastomes[n].genes) for n in names], color=colors)
    axes[1].set_ylabel("Number of genes")
    axes[1].set_title("Gene content")
    for axis in axes:
        axis.tick_params(axis="x", labelsize=8)
        axis.grid(axis="y", alpha=0.3)
    figure.suptitle("Green = autotroph, orange = parasite")
    figure.tight_layout()

    path = os.path.join(out_dir, "size_and_genes.png")
    figure.savefig(path, dpi=150)
    plt.close(figure)
    return path


def plot_family_counts(plastomes, families, out_dir, count_function):
    """Grouped bar chart: how many genes of each family each species keeps.

    count_function is compare.family_counts; it is passed in as an argument so
    that this module does not have to import compare (no circular imports).
    """
    names = list(plastomes)
    labels = list(families)
    width = 0.8 / len(names)

    figure, axis = plt.subplots(figsize=(10, 4.5))
    for index, name in enumerate(names):
        counts = count_function(plastomes[name])
        positions = [i + index * width for i in range(len(labels))]
        axis.bar(positions, [counts[label] for label in labels],
                 width=width, label=name)

    axis.set_xticks([i + 0.4 - width / 2 for i in range(len(labels))])
    axis.set_xticklabels([label.split(" (")[0] for label in labels])
    axis.set_ylabel("Genes present")
    axis.set_title("Genes kept in each gene family")
    axis.legend(fontsize=8)
    axis.grid(axis="y", alpha=0.3)
    figure.tight_layout()

    path = os.path.join(out_dir, "gene_families.png")
    figure.savefig(path, dpi=150)
    plt.close(figure)
    return path


def plot_presence_heatmap(plastomes, genes, out_dir, title, file_name):
    """Presence/absence map for a chosen list of genes."""
    names = list(plastomes)
    matrix = [[1 if gene in plastomes[name].genes else 0 for gene in genes]
              for name in names]

    width = max(5.0, 1.8 + 0.45 * len(genes))
    height = max(2.6, 1.8 + 0.45 * len(names))
    figure, axis = plt.subplots(figsize=(width, height))
    axis.imshow(matrix, cmap="Greens", vmin=0, vmax=1, aspect="auto")
    axis.set_xticks(range(len(genes)))
    axis.set_xticklabels(genes, rotation=90, fontsize=8)
    axis.set_yticks(range(len(names)))
    axis.set_yticklabels(names, fontsize=8)
    axis.set_title(title + "\n(dark = present, white = lost)", fontsize=10)
    figure.tight_layout()

    path = os.path.join(out_dir, file_name)
    figure.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(figure)
    return path


def plot_identity_heatmap(names, matrix, out_dir, gene):
    """Heat map of pairwise protein identity, with the numbers written in."""
    figure, axis = plt.subplots(figsize=(1.5 + 1.1 * len(names),
                                         1.2 + 0.9 * len(names)))
    lowest = min(min(row) for row in matrix)
    image = axis.imshow(matrix, cmap="YlGnBu", vmin=lowest, vmax=100)
    axis.set_xticks(range(len(names)))
    axis.set_xticklabels([n.replace(" ", "\n") for n in names], fontsize=8)
    axis.set_yticks(range(len(names)))
    axis.set_yticklabels(names, fontsize=8)
    for i in range(len(names)):
        for j in range(len(names)):
            axis.text(j, i, f"{matrix[i][j]:.1f}", ha="center", va="center",
                      fontsize=8, color="black")
    figure.colorbar(image, label="% identity")
    axis.set_title(f"{gene} protein identity")
    figure.tight_layout()

    path = os.path.join(out_dir, f"identity_{gene}.png")
    figure.savefig(path, dpi=150)
    plt.close(figure)
    return path


def plot_tree(tree, out_dir):
    """Draw the neighbour-joining tree built from gene content."""
    figure, axis = plt.subplots(figsize=(8, 4.5))

    def leaf_label(clade):
        """Show species names on the leaves only, without underscores."""
        return clade.name.replace("_", " ") if clade.is_terminal() else None

    Phylo.draw(tree, axes=axis, do_show=False, label_func=leaf_label)
    axis.set_title("Neighbour-joining tree from plastid gene content")
    figure.tight_layout()

    path = os.path.join(out_dir, "gene_content_tree.png")
    figure.savefig(path, dpi=150)
    plt.close(figure)
    return path
