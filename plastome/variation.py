"""Variation inside genes that parasite and autotroph plastomes share.

Question: when a gene is still there in both the autotroph (tobacco) and a
parasite, how much has it changed? We take the DNA of the same gene from each
GenBank file, align it to the tobacco copy with Align.PairwiseAligner and
record, for every position of the tobacco gene:

    match      the parasite has the same base
    mismatch   the parasite has a different base (a point mutation)
    deletion   the parasite has no base here (a gap in the parasite)

Bases that exist only in the parasite (insertions) are counted separately,
because they sit *between* two tobacco positions.

Genes suggested for the comparison: accD (a protein gene that is often
reduced in parasites) and the rRNA genes rrn16 and rrn23 (very conserved).
We also add rbcL, the marker gene of the protein analysis in main.py.
"""

import re
from dataclasses import dataclass, field

import numpy as np
from Bio import Align, SeqIO

from .parse import feature_gene_name, is_pseudogene, rrna_name_from_product

MATCH, MISMATCH, DELETION = 0, 1, 2


def canonical_name(name):
    """Give rRNA genes one spelling: 'rrn16S' and 'rrn16' both become 'rrn16'."""
    if name is None:
        return None
    found = re.fullmatch(r"rrn(\d+(?:\.\d+)?)S?", name, flags=re.IGNORECASE)
    return "rrn" + found.group(1) if found else name


def gene_sequence(path, gene):
    """Return (DNA sequence, status) of one gene from a GenBank file.

    status is "functional" (a working copy exists), "pseudogene" (only copies
    marked /pseudo exist - we still use the DNA, it shows how far the gene has
    decayed) or "absent" (the gene is not in the record; sequence is None).
    The sequence is read in the coding direction, whatever strand the gene
    sits on. Genes in the inverted repeat appear twice; we take the first copy.
    """
    record = SeqIO.read(path, "genbank")
    wanted = canonical_name(gene)
    working = broken = None

    for feature in record.features:
        if feature.type not in ("gene", "CDS", "rRNA"):
            continue
        name = feature_gene_name(feature)
        if name is None and feature.type == "rRNA":
            name = rrna_name_from_product(feature.qualifiers.get("product", [""])[0])
        if canonical_name(name) != wanted:
            continue
        if is_pseudogene(feature):
            broken = broken or feature
        elif feature.type in ("CDS", "rRNA"):
            working = feature
            break

    if working is not None:
        return str(working.extract(record.seq)).upper(), "functional"
    if broken is not None:
        return str(broken.extract(record.seq)).upper(), "pseudogene"
    return None, "absent"


def make_nucleotide_aligner(match=2, mismatch=-3, open_gap=-5, extend_gap=-2):
    """Global DNA aligner. Gaps cost more than mismatches, so the alignment
    only opens a gap when several bases really are missing."""
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = match
    aligner.mismatch_score = mismatch
    aligner.open_gap_score = open_gap
    aligner.extend_gap_score = extend_gap
    return aligner


@dataclass
class Comparison:
    """One gene of one species aligned to the reference copy.

    states[i] describes reference position i (0-based): MATCH, MISMATCH or
    DELETION. other_bases[i] is the base found there ('-' for a deletion).
    insertions is a list of (reference position, number of extra bases).
    """

    reference: str
    states: list
    other_bases: list
    insertions: list = field(default_factory=list)

    @property
    def matches(self):
        return self.states.count(MATCH)

    @property
    def mismatches(self):
        return self.states.count(MISMATCH)

    @property
    def deleted_bases(self):
        return self.states.count(DELETION)

    @property
    def inserted_bases(self):
        return sum(length for _, length in self.insertions)

    @property
    def identity(self):
        """% identity over the whole alignment (matches / alignment columns)."""
        columns = len(self.states) + self.inserted_bases
        return 100 * self.matches / columns if columns else 0.0

    def positions(self, state):
        """1-based reference positions in the given state."""
        return [i + 1 for i, value in enumerate(self.states) if value == state]

    def window_identity(self, window=50):
        """% of matching positions in a sliding window along the gene."""
        window = max(1, min(window, len(self.states)))
        matches = np.array([state == MATCH for state in self.states], dtype=float)
        padded = np.concatenate([np.full(window // 2, np.nan), matches,
                                 np.full(window - window // 2 - 1, np.nan)])
        sums = np.convolve(np.nan_to_num(padded), np.ones(window), mode="valid")
        counts = np.convolve((~np.isnan(padded)).astype(float), np.ones(window),
                             mode="valid")
        return 100 * sums / counts


def compare_to_reference(reference, other, aligner=None):
    """Align `other` to `reference` and return a Comparison."""
    aligner = aligner or make_nucleotide_aligner()
    alignment = aligner.align(reference, other)[0]

    states = [DELETION] * len(reference)
    other_bases = ["-"] * len(reference)
    insertions = []
    previous_query_end = 0

    for (t_start, t_end), (q_start, q_end) in zip(*alignment.aligned):
        if q_start > previous_query_end:                 # extra bases in `other`
            insertions.append((int(t_start), int(q_start - previous_query_end)))
        for offset in range(t_end - t_start):
            ref_base = reference[t_start + offset]
            base = other[q_start + offset]
            states[t_start + offset] = MATCH if ref_base == base else MISMATCH
            other_bases[t_start + offset] = base
        previous_query_end = q_end

    if len(other) > previous_query_end:                  # extra bases at the end
        insertions.append((len(reference), len(other) - previous_query_end))

    return Comparison(reference, states, other_bases, insertions)


@dataclass
class GeneResult:
    """The outcome for one gene in one species."""

    gene: str
    species: str
    status: str                  # functional / pseudogene / absent
    length: int                  # bases of the gene in this species (0 if absent)
    comparison: Comparison = None


def analyse_gene(paths, gene, reference_species, aligner=None):
    """Compare one gene of every species with the reference species.

    Returns (reference sequence or None, reference status, [GeneResult ...]).
    """
    aligner = aligner or make_nucleotide_aligner()
    found = {species: gene_sequence(path, gene) for species, path in paths.items()}
    reference_sequence, reference_status = found[reference_species]

    results = []
    for species, (sequence, status) in found.items():
        if species == reference_species:
            continue
        comparison = None
        if sequence and reference_sequence:
            comparison = compare_to_reference(reference_sequence, sequence, aligner)
        results.append(GeneResult(gene, species, status,
                                  len(sequence) if sequence else 0, comparison))
    return reference_sequence, reference_status, results
