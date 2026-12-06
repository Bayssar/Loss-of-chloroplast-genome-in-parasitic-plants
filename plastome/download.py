"""Download complete plastid genomes from NCBI and cache them on disk.

Every record is downloaded only once: if the GenBank file is already in the
data folder, the cached copy is used. This keeps the NCBI servers happy and
makes the program fast to re-run while you develop it.
"""

import os
import socket
import time

from Bio import Entrez

# NCBI asks every user to identify themselves. Put your own address here.
Entrez.email = "ensbysr7@gmail.com"

# Give up on a network call after 60 seconds instead of waiting forever
socket.setdefaulttimeout(60)

# Seconds to wait between two requests (NCBI allows 3 per second without a key)
REQUEST_DELAY = 0.5


def cache_path(species, data_dir):
    """Return the local file name used for one species."""
    safe_name = species.replace(" ", "_").replace("/", "_")
    return os.path.join(data_dir, safe_name + "_plastome.gb")


def _first_hit(query):
    """Run one NCBI search and return the first id, or None."""
    handle = Entrez.esearch(db="nucleotide", term=query, retmax=1, sort="relevance")
    result = Entrez.read(handle)
    handle.close()
    time.sleep(REQUEST_DELAY)
    id_list = result["IdList"]
    return id_list[0] if id_list else None


def search_plastome_id(species):
    """Return the NCBI id of the best complete plastome for a species.

    RefSeq records (accessions starting with NC_) are tried first: they are
    curated reference genomes with consistent gene annotation. Only if a
    species has no RefSeq plastome do we fall back to any complete plastome.
    Returns None when nothing is found.
    """
    query = (f'"{species}"[Organism] AND (chloroplast[Title] OR plastid[Title]) '
             f'AND "complete genome"[Title]')
    return _first_hit(query + " AND refseq[filter]") or _first_hit(query)


def fetch_plastome(species, data_dir="data"):
    """Download the plastome of one species as GenBank and return the file path.

    Returns None when no record is found. Raises whatever Bio.Entrez raises
    when the network is unavailable, so the caller can decide what to do.
    """
    os.makedirs(data_dir, exist_ok=True)
    path = cache_path(species, data_dir)
    if os.path.exists(path):
        return path

    record_id = search_plastome_id(species)
    if record_id is None:
        return None

    handle = Entrez.efetch(db="nucleotide", id=record_id,
                           rettype="gbwithparts", retmode="text")
    text = handle.read()
    handle.close()
    time.sleep(REQUEST_DELAY)

    with open(path, "w") as file_handle:
        file_handle.write(text)
    return path


def fetch_many(species_list, data_dir="data"):
    """Download several plastomes. Returns {species: path} for the successful ones."""
    paths = {}
    for species in species_list:
        try:
            path = fetch_plastome(species, data_dir)
        except Exception as error:                       # network / server problem
            print(f"  [skip] {species}: {error}")
            continue
        if path is None:
            print(f"  [skip] {species}: no complete plastome found at NCBI")
        else:
            paths[species] = path
            print(f"  [ok]   {species} -> {path}")
    return paths
