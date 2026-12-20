"""BME355 final project - main program.

Plastome gene loss in parasitic plants: Nicotiana vs. Cuscuta

    python main.py              download from NCBI and analyse
    python main.py --offline    analyse the GenBank files already in data/
    python main.py --help       all options

Before the first run:
    pip install -r requirements.txt
    then put your own e-mail address in plastome/download.py
"""

import argparse
import os
import sys

from Bio import Phylo

from plastome import compare, download, parse, plots, report, variation

# The species to compare. Add or remove lines freely; the rest adapts.
SPECIES = {
    "Nicotiana tabacum": "autotroph",      # tobacco, the classic model plant
    "Ipomoea purpurea": "autotroph",       # morning glory: Cuscuta's own family
    "Cuscuta gronovii": "parasite",        # still has some photosynthesis
    "Cuscuta reflexa": "parasite",         # further along the loss gradient
    "Cuscuta campestris": "parasite",      # strongly reduced plastome
}
REFERENCE = "Nicotiana tabacum"            # losses are measured against this one
MARKER_GENE = "rbcL"                       # marker for the protein alignments
# Genes that parasite and relatives share, compared base by base (step 8).
# accD and the rRNA genes rrn16 / rrn23 were suggested by the instructor.
VARIATION_GENES = ["accD", "rrn16", "rrn23", "rbcL"]

# data/ and results/ always live next to this file, wherever you start Python
# from (for example with the Run button in VS Code)
BASE_DIR = os.path.dirname(os.path.abspath(__file__))


def parse_arguments():
    """Read the command line options."""
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--offline", action="store_true",
                        help="do not contact NCBI, use the files in the data folder")
    parser.add_argument("--data-dir", default=os.path.join(BASE_DIR, "data"),
                        help="folder with the GenBank files (default: data)")
    parser.add_argument("--results-dir", default=os.path.join(BASE_DIR, "results"),
                        help="folder for the tables and figures (default: results)")
    parser.add_argument("--marker", default=MARKER_GENE,
                        help=f"marker gene for the alignments (default: {MARKER_GENE})")
    return parser.parse_args()


def collect_paths(args):
    """Return {species: GenBank path}, downloading them first unless --offline."""
    if args.offline:
        paths = {}
        for species in SPECIES:
            path = download.cache_path(species, args.data_dir)
            if os.path.exists(path):
                paths[species] = path
                print(f"  [ok]   {species} -> {path}")
            else:
                print(f"  [skip] {species}: not in {args.data_dir}")
        return paths
    return download.fetch_many(list(SPECIES), args.data_dir)


def main():
    args = parse_arguments()
    os.makedirs(args.results_dir, exist_ok=True)

    print("=" * 70)
    print("BME355 final project - plastome gene loss in parasitic plants")
    print("=" * 70)

    print("\n1) Getting the plastid genomes")
    paths = collect_paths(args)
    if not paths:
        print("\nNo GenBank files available. Run once without --offline "
              "while you have internet access.")
        return 1

    print("\n2) Reading the GenBank records")
    plastomes = parse.read_many(paths)
    if REFERENCE not in plastomes:
        print(f"\nThe reference species ({REFERENCE}) is missing, stopping.")
        return 1
    print(f"  {len(plastomes)} plastomes loaded")

    print("\n3) Overview")
    report.print_overview(plastomes, SPECIES)
    report.write_overview(plastomes, SPECIES, args.results_dir)

    print("\n4) Which genes did the parasites lose?")
    report.print_loss_summary(plastomes, REFERENCE, compare.lost_genes)
    report.write_lost_genes(plastomes, REFERENCE, compare.lost_genes, args.results_dir)
    report.write_presence_table(plastomes, args.results_dir)

    print(f"\n5) {args.marker} protein identity between the species")
    names, matrix = compare.marker_identity_table(plastomes, args.marker)
    if len(names) >= 2:
        for name, row in zip(names, matrix):
            others = ", ".join(f"{value:.1f}" for value in row)
            print(f"  {name:<26} {others}")
        report.write_identity_matrix(names, matrix, args.marker, args.results_dir)
    else:
        print(f"  not enough species carry {args.marker} "
              f"(that is itself a result: the gene may be lost)")

    print("\n6) Tree from plastid gene content")
    tree_names, lower = compare.gene_content_distance_matrix(plastomes)
    tree = compare.build_tree(tree_names, lower)
    Phylo.draw_ascii(tree)
    Phylo.write(tree, os.path.join(args.results_dir, "gene_content_tree.nwk"), "newick")

    print("\n7) Figures")
    made = [
        plots.plot_size_and_genes(plastomes, SPECIES, args.results_dir),
        plots.plot_family_counts(plastomes, compare.GENE_FAMILIES,
                                 args.results_dir, compare.family_counts),
        plots.plot_presence_heatmap(plastomes, plastomes[REFERENCE].ndh_genes(),
                                    args.results_dir,
                                    "ndh genes of " + REFERENCE,
                                    "ndh_heatmap.png"),
        plots.plot_tree(tree, args.results_dir),
    ]
    if len(names) >= 2:
        made.append(plots.plot_identity_heatmap(names, matrix,
                                                args.results_dir, args.marker))
    for path in made:
        print("  saved", os.path.relpath(path, BASE_DIR))

    print("\n8) Variation inside shared genes (" + ", ".join(VARIATION_GENES) + ")")
    aligner = variation.make_nucleotide_aligner()
    gene_paths = {name: path for name, path in paths.items() if name in plastomes}
    all_rows = []
    for gene in VARIATION_GENES:
        reference_dna, reference_status, rows = variation.analyse_gene(
            gene_paths, gene, REFERENCE, aligner)
        if reference_dna is None:
            print(f"  {gene}: not found in {REFERENCE}, skipped")
            continue
        all_rows.extend(rows)
        figure_path = plots.plot_variation(gene, REFERENCE, rows, args.results_dir)
        if figure_path:
            print("  saved", os.path.relpath(figure_path, BASE_DIR))
    report.print_variation_summary(all_rows, REFERENCE)
    for path in report.write_variation_tables(all_rows, REFERENCE, args.results_dir):
        print("  saved", os.path.relpath(path, BASE_DIR))

    print(f"\nDone. All tables and figures are in the "
          f"'{os.path.relpath(args.results_dir, BASE_DIR)}' folder.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
