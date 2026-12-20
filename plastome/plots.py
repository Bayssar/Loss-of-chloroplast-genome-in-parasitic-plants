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


def plot_variation(gene, reference_name, results, out_dir, window=50):
    """Show where a gene differs from the reference, base by base.

    Top: one row per species. Along the reference gene, a red line is a
    mismatch (mutation), a black line is a gap (deletion in that species) and
    a blue triangle is an insertion. Bottom: % identity in a sliding window.
    results is the list of GeneResult objects from variation.analyse_gene.
    """
    shown = [r for r in results if r.comparison is not None]
    skipped = [f"{r.species} ({r.status})" for r in results if r.comparison is None]
    if not shown:
        return None

    length = len(shown[0].comparison.states)
    figure, (strips, lines) = plt.subplots(
        2, 1, figsize=(11, 2.6 + 0.55 * len(shown) + 2.6), sharex=True,
        gridspec_kw={"height_ratios": [0.55 * len(shown) + 0.8, 2.6]})

    labels = []
    for row, result in enumerate(shown):
        comparison = result.comparison
        strips.add_patch(plt.Rectangle((0, row - 0.4), length, 0.8,
                                       color="#cfe8cf", linewidth=0))
        for state, color in ((1, "#d62828"), (2, "#111111")):
            positions = [p - 0.5 for p in comparison.positions(state)]
            strips.vlines(positions, row - 0.4, row + 0.4, color=color, linewidth=0.8)
        if comparison.insertions:
            strips.plot([min(pos, length) for pos, _ in comparison.insertions],
                        [row + 0.5] * len(comparison.insertions), "v",
                        color="#1d4ed8", markersize=3.5, linestyle="none")
        label = result.species.replace(" ", "\n", 1)
        if result.status == "pseudogene":
            label += " (pseudo)"
        labels.append(label)
        lines.plot(range(1, length + 1), comparison.window_identity(window),
                   linewidth=1.3, label=f"{result.species} ({comparison.identity:.1f}%)")

    strips.set_ylim(-0.7, len(shown) - 0.2)
    strips.set_yticks(range(len(shown)))
    strips.set_yticklabels(labels, fontsize=8)
    strips.invert_yaxis()
    strips.set_xlim(0, length)
    handles = [plt.Rectangle((0, 0), 1, 1, color="#cfe8cf"),
               plt.Line2D([], [], color="#d62828"),
               plt.Line2D([], [], color="#111111"),
               plt.Line2D([], [], color="#1d4ed8", marker="v", linestyle="none")]
    strips.legend(handles, ["identical base", "mismatch (mutation)",
                            "gap (base missing)", "insertion"],
                  fontsize=7, ncol=4, loc="lower center",
                  bbox_to_anchor=(0.5, 1.0), frameon=False)

    # zoom in when every species is very similar, so small dips stay visible
    lowest = min(float(r.comparison.window_identity(window).min()) for r in shown)
    lines.set_ylim(max(0.0, 10 * int((lowest - 5) // 10)), 101)
    lines.set_ylabel(f"% identity ({window}-bp window)")
    lines.set_xlabel(f"Position in the {reference_name} {gene} gene (bp)")
    lines.grid(alpha=0.3)
    lines.legend(fontsize=7, loc="lower left", ncol=2)

    title = f"{gene}: variation compared with {reference_name}"
    if skipped:
        title += "\nnot shown: " + ", ".join(skipped)
    figure.suptitle(title, fontsize=10)
    figure.tight_layout()

    path = os.path.join(out_dir, f"variation_{gene}.png")
    figure.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(figure)
    return path
