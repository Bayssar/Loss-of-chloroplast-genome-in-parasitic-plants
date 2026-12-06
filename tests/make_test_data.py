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
