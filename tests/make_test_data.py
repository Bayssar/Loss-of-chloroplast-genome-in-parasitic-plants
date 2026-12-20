"""Create small, clearly artificial GenBank files for testing.

These are NOT real plastomes: they are a few hundred bases long and carry a
handful of invented genes. They exist only so that the code can be tested
without an internet connection. Never use them for the results in the
presentation - run main.py with real NCBI data for that.
"""

import os
import random

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, SimpleLocation

# gene name -> state in (autotroph, mild parasite, strong parasite)
#   True     functional gene
#   False    absent
#   "pseudo" only a pseudogene copy is left
#   "both"   two copies (like the inverted repeat): one functional, one broken
TEST_GENES = {
    "rbcL": (True, True, False),
    "matK": (True, True, True),
    "psbA": (True, True, False),
    "psaB": (True, True, False),
    "ndhA": (True, False, False),
    "ndhB": (True, False, False),
    "ndhD": (True, "pseudo", False),
    "ndhF": (True, True, False),
    "rpoA": (True, True, True),
    "rps4": (True, True, True),
    "rpl2": ("both", True, True),
}

PROFILES = {
    "Test autotroph": 0,
    "Test mild parasite": 1,
    "Test strong parasite": 2,
}


def make_record(species, profile_index, seed):
    """Build one artificial GenBank record."""
    random.seed(seed)
    features = []
    position = 0
    for gene, states in TEST_GENES.items():
        state = states[profile_index]
        if state is False:
            continue

        copies = {True: [False], "pseudo": [True], "both": [False, True]}[state]
        for broken in copies:
            location = SimpleLocation(position, position + 90)
            if broken:
                features.append(SeqFeature(location, type="gene",
                                           qualifiers={"gene": [gene], "pseudo": [""]}))
            else:
                features.append(SeqFeature(location, type="gene",
                                           qualifiers={"gene": [gene]}))
                protein = "".join(random.choice("ACDEFGHIKLMNPQRSTVWY")
                                  for _ in range(29))
                features.append(SeqFeature(location, type="CDS",
                                           qualifiers={"gene": [gene],
                                                       "translation": [protein]}))
            position += 100

    sequence = Seq("".join(random.choice("ACGT") for _ in range(max(position, 100))))
    record = SeqRecord(sequence, id=f"TEST{seed:05d}.1", name="TESTREC",
                       description=f"{species} artificial test plastome")
    record.annotations["molecule_type"] = "DNA"
    record.annotations["organism"] = species
    record.features = features
    return record


def write_test_data(data_dir="test_data"):
    """Write one GenBank file per test species. Returns {species: path}."""
    from Bio import SeqIO

    os.makedirs(data_dir, exist_ok=True)
    paths = {}
    for seed, (species, profile_index) in enumerate(PROFILES.items(), start=1):
        path = os.path.join(data_dir, species.replace(" ", "_") + "_plastome.gb")
        SeqIO.write(make_record(species, profile_index, seed), path, "genbank")
        paths[species] = path
    return paths


if __name__ == "__main__":
    for species, path in write_test_data().items():
        print("wrote", path)


# ---------------------------------------------------------------------------
# Test files for plastome/variation.py: three records that share DNA genes
# ---------------------------------------------------------------------------

def _random_dna(length, seed):
    random.seed(seed)
    return "".join(random.choice("ACGT") for _ in range(length))


def mutate(sequence, substitutions=(), delete=None, insert=None):
    """Return a copy of `sequence` with known changes (all positions 0-based).

    substitutions: {position: new base}; delete: (start, end); insert: (position, bases)
    """
    bases = list(sequence)
    for position, base in dict(substitutions).items():
        bases[position] = base
    text = "".join(bases)
    if delete:
        text = text[:delete[0]] + text[delete[1]:]
    if insert:
        text = text[:insert[0]] + insert[1] + text[insert[0]:]
    return text


# The 'true' genes of the test autotroph
ACCD_DNA = _random_dna(300, 11)
RRN16_DNA = _random_dna(240, 12)
RRN23_DNA = _random_dna(270, 13)


def make_variation_record(species, accd, accd_state, rrn16, rrn23, seed):
    """Build a record that carries accD (CDS), rrn16 and rrn23 (rRNA).

    accd_state: "functional", "pseudo" or None (gene absent).
    The record deliberately mimics the awkward spellings of real files:
    rrn16 has only /product (like the tobacco reference), rrn23 is called
    'rrn23S', and accD sits on the minus strand in the mild parasite.
    """
    random.seed(seed)
    spacer = lambda: "".join(random.choice("ACGT") for _ in range(30))   # noqa: E731
    pieces, features, position = [], [], 0

    def add(sequence, feature_type, qualifiers, strand=1):
        nonlocal position
        text = sequence if strand == 1 else str(Seq(sequence).reverse_complement())
        location = SimpleLocation(position, position + len(text), strand=strand)
        features.append(SeqFeature(location, type=feature_type, qualifiers=qualifiers))
        pieces.append(text)
        position += len(text)
        pieces.append(spacer())
        position += 30

    if accd_state:
        qualifiers = {"gene": ["accD"]}
        if accd_state == "pseudo":
            qualifiers["pseudo"] = [""]
        add(accd, "CDS", qualifiers, strand=-1 if species == "Test mild parasite" else 1)
    add(rrn16, "rRNA", {"product": ["16S ribosomal RNA"]})
    add(rrn23, "rRNA", {"gene": ["rrn23S"], "product": ["23S ribosomal RNA"]})

    record = SeqRecord(Seq("".join(pieces)), id=f"VAR{seed:05d}.1", name="VARREC",
                       description=f"{species} artificial gene test record")
    record.annotations["molecule_type"] = "DNA"
    record.annotations["organism"] = species
    record.features = features
    return record


def write_variation_test_data(data_dir):
    """Write three GenBank files for the variation tests. Returns {species: path}."""
    from Bio import SeqIO

    os.makedirs(data_dir, exist_ok=True)
    records = {
        "Test autotroph": make_variation_record(
            "Test autotroph", ACCD_DNA, "functional", RRN16_DNA, RRN23_DNA, 21),
        # mild parasite: 2 mismatches in accD, one 3-bp deletion in rrn23, minus strand
        "Test mild parasite": make_variation_record(
            "Test mild parasite",
            mutate(ACCD_DNA, {10: "A" if ACCD_DNA[10] != "A" else "C",
                              200: "G" if ACCD_DNA[200] != "G" else "T"}),
            "functional", RRN16_DNA, mutate(RRN23_DNA, delete=(100, 103)), 22),
        # strong parasite: accD only a pseudogene (frame-breaking 1-bp deletion)
        "Test strong parasite": make_variation_record(
            "Test strong parasite", mutate(ACCD_DNA, delete=(50, 51)), "pseudo",
            mutate(RRN16_DNA, {5: "A" if RRN16_DNA[5] != "A" else "C"}),
            RRN23_DNA, 23),
    }
    paths = {}
    for species, record in records.items():
        path = os.path.join(data_dir, species.replace(" ", "_") + "_genes.gb")
        SeqIO.write(record, path, "genbank")
        paths[species] = path
    return paths


# ---------------------------------------------------------------------------
# Test files for the machine learning step: records that differ only in WHICH
# genes they carry (parasites lose the ndh genes, like the real Cuscuta).
# ---------------------------------------------------------------------------

NDH_GENES = [f"ndh{letter}" for letter in "ABCDEFGHIJK"]
OTHER_GENES = [f"rpl{n}" for n in range(1, 31)] + [f"psb{n}" for n in range(1, 21)]


def make_gene_set_record(species, genes, seed):
    """GenBank record with one 90-base CDS (and gene feature) per gene name."""
    random.seed(seed)
    features, position = [], 0
    for gene in genes:
        location = SimpleLocation(position, position + 90)
        features.append(SeqFeature(location, type="gene", qualifiers={"gene": [gene]}))
        features.append(SeqFeature(location, type="CDS", qualifiers={
            "gene": [gene],
            "translation": ["".join(random.choice("ACDEFGHIKLMNPQRSTVWY")
                                    for _ in range(29))]}))
        position += 100
    sequence = Seq("".join(random.choice("ACGT") for _ in range(max(position, 100))))
    record = SeqRecord(sequence, id=f"ML{seed:05d}.1", name="MLREC",
                       description=f"{species} artificial gene-set record")
    record.annotations["molecule_type"] = "DNA"
    record.annotations["organism"] = species
    record.features = features
    return record


def gene_set_for(lifestyle, seed):
    """Gene list of an artificial autotroph or parasite.

    Autotroph: everything (occasionally one ordinary gene missing).
    Parasite: no ndh genes (a few 'hemiparasites' keep three), plus a few
    other random losses.
    """
    rng = random.Random(seed)
    genes = list(NDH_GENES + OTHER_GENES)
    if lifestyle == "autotroph":
        if rng.random() < 0.3:
            genes.remove(rng.choice(OTHER_GENES))
        return genes
    keep_ndh = rng.sample(NDH_GENES, 3) if rng.random() < 0.2 else []
    genes = [g for g in genes if not g.startswith("ndh") or g in keep_ndh]
    for gene in rng.sample(OTHER_GENES, rng.randint(0, 8)):
        genes.remove(gene)
    return genes


def write_ml_test_data(data_dir, lifestyles):
    """Write one GenBank file per species; file names follow download.cache_path."""
    from Bio import SeqIO
    from plastome import download

    os.makedirs(data_dir, exist_ok=True)
    paths = {}
    for seed, (species, lifestyle) in enumerate(lifestyles.items(), start=100):
        path = download.cache_path(species, data_dir)
        SeqIO.write(make_gene_set_record(species, gene_set_for(lifestyle, seed), seed),
                    path, "genbank")
        paths[species] = path
    return paths
