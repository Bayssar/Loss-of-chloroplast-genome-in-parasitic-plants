"""Read a GenBank plastome file into a simple Plastome object.

A GenBank record holds the whole sequence plus a long list of features
(gene, CDS, tRNA, rRNA ...). For this project we only need:

    * the accession and the organism name
    * the total length and the GC content
    * the set of functional gene names
    * the set of pseudogenes (genes GenBank marks with /pseudo or /pseudogene)
    * the protein sequence of a few marker genes (rbcL, matK, psbA)

Pseudogenes matter in parasitic plants: a gene that is no longer needed first
decays into a pseudogene and only later disappears completely. Counting a
pseudogene as a working gene would hide exactly the loss we want to measure.
"""

import re
from dataclasses import dataclass, field

from Bio import SeqIO
from Bio.SeqUtils import gc_fraction

# Marker genes we keep the protein sequence of, for the alignments later
MARKER_GENES = ("rbcL", "matK", "psbA")


@dataclass
class Plastome:
    """Everything this project needs to know about one plastid genome."""

    species: str
    accession: str
    length: int
    gc_percent: float
    genes: set = field(default_factory=set)
    pseudogenes: set = field(default_factory=set)
    proteins: dict = field(default_factory=dict)

    def ndh_genes(self):
        """Return the sorted ndh genes (NADH dehydrogenase complex)."""
        return sorted(gene for gene in self.genes if gene.lower().startswith("ndh"))

    def __len__(self):
        """len(plastome) gives the number of genes, which reads nicely."""
        return len(self.genes)


# Three-letter amino acid code -> one letter, for naming tRNA genes
AMINO_ACIDS = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "fMet": "fM", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T",
    "Trp": "W", "Tyr": "Y", "Val": "V",
}


def clean_trna_name(name):
    """Bring the different tRNA spellings to one form: 'trn' + amino acid.

    Submitters write the same tRNA gene in different ways:
        'trnH-GUG'        (modern style, with the anticodon)
        'tRNA-His (GUG)'  (older style)
        'trnH'            (the tobacco reference, no anticodon at all)
    All three become 'trnH'. Because the tobacco reference has no anticodons,
    tRNAs are compared per amino acid, not per anticodon.
    """
    if name.lower().startswith("trna-"):
        # Older style 'tRNA-His (GUG)' or 'tRNA-fM (CAU)'. Careful: 'trnA-UGC'
        # also starts with 'trna-' in lower case, so check the amino acid part.
        amino_acid = name[5:].split("(")[0].strip()
        one_letter_codes = set(AMINO_ACIDS.values())
        code = (AMINO_ACIDS.get(amino_acid)
                or AMINO_ACIDS.get(amino_acid.capitalize())
                or (amino_acid if amino_acid in one_letter_codes else None))
        if code:
            return "trn" + code
    return name.split("-")[0]                       # 'trnH-GUG' -> 'trnH'


def rrna_name_from_product(product):
    """'16S ribosomal RNA' -> 'rrn16', '4.5S ribosomal RNA' -> 'rrn4.5'."""
    match = re.match(r"\s*([\d.]+)\s*S\s+ribosomal RNA", product)
    return "rrn" + match.group(1) if match else None


def feature_gene_name(feature):
    """Return the cleaned gene name of a feature, or None if it has none.

    Most records give the name in /gene. Some (like the tobacco reference)
    leave /gene out for RNA genes and only give /product, so we fall back
    to the product name for tRNA and rRNA features.
    """
    qualifiers = feature.qualifiers
    if "gene" in qualifiers:
        return clean_gene_name(qualifiers["gene"][0])
    product = qualifiers.get("product", [""])[0]
    if feature.type == "rRNA":
        return rrna_name_from_product(product)
    if feature.type == "tRNA" and product.lower().startswith("trna-"):
        return clean_trna_name(product)
    return None


def clean_gene_name(raw_name):
    """Normalise a gene name so the same gene is not counted twice.

    GenBank files are not perfectly consistent: 'ndhA', 'NDHA' and 'ndhA '
    all mean the same gene. We keep the usual lower-case-prefix spelling.
    tRNA genes get their own cleaning step (see clean_trna_name).
    """
    name = raw_name.strip()
    if name.lower().startswith("trn"):
        return clean_trna_name(name)
    for prefix in ("ndh", "psb", "psa", "rpl", "rps", "pet", "atp", "rbc",
                   "ycf", "ccs", "mat", "inf", "clp", "acc", "cem", "rpo"):
        if name.lower().startswith(prefix):
            return prefix + name[len(prefix):]
    return name


def is_pseudogene(feature):
    """True when GenBank marks a feature as a pseudogene."""
    return "pseudo" in feature.qualifiers or "pseudogene" in feature.qualifiers


def read_plastome(path, species=None):
    """Read one GenBank file and return a Plastome object.

    A gene counts as functional if at least one of its features is NOT marked
    as a pseudogene (genes in the inverted repeat appear twice, and sometimes
    only one copy is broken). It counts as a pseudogene only if every copy is.
    """
    record = SeqIO.read(path, "genbank")
    genes = set()
    pseudo_names = set()
    proteins = {}

    for feature in record.features:
        if feature.type not in ("gene", "CDS", "tRNA", "rRNA"):
            continue
        name = feature_gene_name(feature)
        if name is None:
            continue

        if is_pseudogene(feature):
            pseudo_names.add(name)
            continue

        genes.add(name)
        if (feature.type == "CDS" and name in MARKER_GENES
                and "translation" in feature.qualifiers):
            proteins[name] = feature.qualifiers["translation"][0]

    return Plastome(
        species=species or record.annotations.get("organism", record.id),
        accession=record.id,
        length=len(record.seq),
        gc_percent=gc_fraction(record.seq) * 100,
        genes=genes,
        pseudogenes=pseudo_names - genes,
        proteins=proteins,
    )


def read_many(paths):
    """Read several GenBank files. paths is {species: file path}."""
    plastomes = {}
    for species, path in paths.items():
        try:
            plastomes[species] = read_plastome(path, species)
        except (ValueError, OSError) as error:
            print(f"  [skip] could not read {path}: {error}")
    return plastomes
