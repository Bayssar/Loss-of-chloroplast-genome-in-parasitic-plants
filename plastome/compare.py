"""Compare plastomes: gene sets, protein alignments, distances and a tree.

The biological question: an autotrophic plant has to photosynthesise, so it
needs its full set of plastid genes. A parasitic plant takes sugars from its
host, so the genes of the photosynthesis machinery - above all the ndh genes
and later psa/psb - are free to decay and are eventually lost. We measure
that loss by comparing gene sets, and we measure sequence divergence by
aligning the marker proteins.
"""

from Bio import Align
from Bio.Align import substitution_matrices
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

# Gene families of the photosynthesis machinery, for the per-family summary
GENE_FAMILIES = {
    "ndh (NADH dehydrogenase)": "ndh",
    "psa (photosystem I)": "psa",
    "psb (photosystem II)": "psb",
    "rpo (plastid RNA polymerase)": "rpo",
    "rps (small ribosomal subunit)": "rps",
    "rpl (large ribosomal subunit)": "rpl",
}


def make_aligner(matrix_name="BLOSUM62", open_gap=-8, extend_gap=-4):
    """Return a PairwiseAligner set up like the example in Lecture 9."""
    aligner = Align.PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load(matrix_name)
    aligner.open_gap_score = open_gap
    aligner.extend_gap_score = extend_gap
    return aligner


def lost_genes(reference, other):
    """Genes present in the reference plastome but missing in the other one."""
    return sorted(reference.genes - other.genes)


def gained_genes(reference, other):
    """Genes present in the other plastome but not in the reference."""
    return sorted(other.genes - reference.genes)


def shared_genes(reference, other):
    """Genes both plastomes have."""
    return sorted(reference.genes & other.genes)


def family_counts(plastome):
    """Count how many genes of each family a plastome still has."""
    counts = {}
    for label, prefix in GENE_FAMILIES.items():
        counts[label] = sum(1 for gene in plastome.genes
                            if gene.lower().startswith(prefix))
    return counts


def percent_identity(seq_a, seq_b, aligner=None):
    """Align two proteins and return (percent identity, alignment score).

    Identity is counted over the shorter sequence, exactly as in the
    calcSeqIdentity() example from the lecture.
    """
    aligner = aligner or make_aligner()
    best = aligner.align(seq_a, seq_b)[0]
    aligned_a, aligned_b = best[0], best[1]
    identical = sum(1 for a, b in zip(aligned_a, aligned_b) if a == b and a != "-")
    return 100.0 * identical / min(len(seq_a), len(seq_b)), float(best.score)


def marker_identity_table(plastomes, gene="rbcL"):
    """Square table of % identity between all plastomes for one marker gene.

    Returns (names, matrix). Species without that protein are left out.
    """
    names = [name for name, p in plastomes.items() if gene in p.proteins]
    aligner = make_aligner()
    size = len(names)
    matrix = [[0.0] * size for _ in range(size)]
    for i in range(size):
        for j in range(i, size):
            if i == j:
                matrix[i][j] = 100.0
                continue
            identity, _ = percent_identity(plastomes[names[i]].proteins[gene],
                                           plastomes[names[j]].proteins[gene],
                                           aligner)
            matrix[i][j] = matrix[j][i] = identity
    return names, matrix


def jaccard_distance(plastome_a, plastome_b):
    """Distance between two gene sets: 1 - (shared / total).

    0.0 means the two plastomes carry exactly the same genes,
    1.0 means they share nothing.
    """
    union = plastome_a.genes | plastome_b.genes
    if not union:
        return 0.0
    intersection = plastome_a.genes & plastome_b.genes
    return 1.0 - len(intersection) / len(union)


def gene_content_distance_matrix(plastomes):
    """Lower-triangle distance matrix of gene content, ready for Bio.Phylo."""
    names = list(plastomes)
    lower = []
    for i, name_i in enumerate(names):
        row = []
        for name_j in names[: i + 1]:
            row.append(jaccard_distance(plastomes[name_i], plastomes[name_j]))
        lower.append(row)
    return names, lower


def build_tree(names, lower_triangle):
    """Neighbour-joining tree from a lower-triangle distance matrix."""
    safe_names = [name.replace(" ", "_") for name in names]
    matrix = DistanceMatrix(safe_names, lower_triangle)
    tree = DistanceTreeConstructor().nj(matrix)
    tree.root_at_midpoint()
    return tree
