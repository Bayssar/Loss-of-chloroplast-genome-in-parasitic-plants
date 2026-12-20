"""plastome: a small toolkit for comparing plastid genomes.

BME355 Introduction to Python - final project
Topic: Plastome gene loss in parasitic plants (Nicotiana vs. Cuscuta)

The package is split into one module per job, as recommended in Lecture 7:

    download  get GenBank records from NCBI and cache them on disk
    parse     read a GenBank file into a simple Plastome object
    compare   set operations, alignments, distance matrix, tree
    plots     matplotlib figures
    report    console table and TSV files
    variation base-by-base differences inside shared genes (accD, rrn16 ...)
    ml        gene table, decision tree, random forest, PCA (scikit-learn)
    ml_plots  figures of the machine learning step

Typical use:

    from plastome import download, parse, compare
    path = download.fetch_plastome("Nicotiana tabacum")
    record = parse.read_plastome(path)
    print(len(record.genes))
"""

__version__ = "1.0"
__all__ = ["download", "parse", "compare", "plots", "report", "variation", "ml", "ml_plots"]
