"""Console output and TSV result files.

Everything the presentation needs as a table is written here. TSV (tab
separated) is used because it opens directly in Excel and is trivial to
write with the plain file methods from Lecture 5 and 6.
"""

import os


def print_overview(plastomes, lifestyles):
    """Print the main summary table to the screen."""
    header = f"{'Species':<26}{'Lifestyle':<12}{'Accession':<14}" \
             f"{'Size(kb)':>9}{'GC%':>7}{'Genes':>7}{'ndh':>6}{'Pseudo':>8}"
    print(header)
    print("-" * len(header))
    for name, plastome in plastomes.items():
        print(f"{name:<26}{lifestyles.get(name, '?'):<12}{plastome.accession:<14}"
              f"{plastome.length / 1000:>9.1f}{plastome.gc_percent:>7.1f}"
              f"{len(plastome.genes):>7}{len(plastome.ndh_genes()):>6}"
              f"{len(plastome.pseudogenes):>8}")


def write_overview(plastomes, lifestyles, out_dir):
    """Write the summary table as TSV."""
    path = os.path.join(out_dir, "overview.tsv")
    with open(path, "w") as handle:
        handle.write("species\tlifestyle\taccession\tlength_bp\tgc_percent"
                     "\tn_genes\tn_ndh_genes\tn_pseudogenes\tpseudogenes\n")
        for name, plastome in plastomes.items():
            handle.write(f"{name}\t{lifestyles.get(name, '?')}\t{plastome.accession}\t"
                         f"{plastome.length}\t{plastome.gc_percent:.2f}\t"
                         f"{len(plastome.genes)}\t{len(plastome.ndh_genes())}\t"
                         f"{len(plastome.pseudogenes)}\t"
                         f"{', '.join(sorted(plastome.pseudogenes))}\n")
    return path


def write_lost_genes(plastomes, reference_name, lost_function, out_dir):
    """Write, for every species, the genes missing compared with the reference."""
    path = os.path.join(out_dir, "lost_genes.tsv")
    reference = plastomes[reference_name]
    with open(path, "w") as handle:
        handle.write("species\tn_lost\tn_lost_ndh\tn_still_pseudogene"
                     "\tlost_genes\tstill_present_as_pseudogene\n")
        for name, plastome in plastomes.items():
            if name == reference_name:
                continue
            lost = lost_function(reference, plastome)
            lost_ndh = [g for g in lost if g.lower().startswith("ndh")]
            decaying = sorted(set(lost) & plastome.pseudogenes)
            handle.write(f"{name}\t{len(lost)}\t{len(lost_ndh)}\t{len(decaying)}\t"
                         f"{', '.join(lost)}\t{', '.join(decaying)}\n")
    return path


def write_presence_table(plastomes, out_dir):
    """Write a gene x species matrix: 1 = present, 0 = absent."""
    path = os.path.join(out_dir, "gene_presence.tsv")
    names = list(plastomes)
    all_genes = sorted(set().union(*(p.genes for p in plastomes.values())))
    with open(path, "w") as handle:
        handle.write("gene\t" + "\t".join(names) + "\n")
        for gene in all_genes:
            row = ["1" if gene in plastomes[name].genes else "0" for name in names]
            handle.write(gene + "\t" + "\t".join(row) + "\n")
    return path


def write_identity_matrix(names, matrix, gene, out_dir):
    """Write the pairwise protein identity table as TSV."""
    path = os.path.join(out_dir, f"identity_{gene}.tsv")
    with open(path, "w") as handle:
        handle.write("species\t" + "\t".join(names) + "\n")
        for name, row in zip(names, matrix):
            handle.write(name + "\t" + "\t".join(f"{value:.2f}" for value in row) + "\n")
    return path


def print_loss_summary(plastomes, reference_name, lost_function):
    """Print the gene losses of each species compared with the reference."""
    reference = plastomes[reference_name]
    for name, plastome in plastomes.items():
        if name == reference_name:
            continue
        lost = lost_function(reference, plastome)
        lost_ndh = [gene for gene in lost if gene.lower().startswith("ndh")]
        decaying = sorted(set(lost) & plastome.pseudogenes)
        print(f"\n{name}")
        print(f"  genes lost vs {reference_name}: {len(lost)}")
        print(f"  of which ndh genes: {len(lost_ndh)}"
              + (f"  -> {', '.join(lost_ndh)}" if lost_ndh else ""))
        if decaying:
            print(f"  still visible as pseudogenes: {', '.join(decaying)}")
        if lost:
            preview = ", ".join(lost[:15])
            if len(lost) > 15:
                preview += f", ... (+{len(lost) - 15} more)"
            print(f"  full list: {preview}")
