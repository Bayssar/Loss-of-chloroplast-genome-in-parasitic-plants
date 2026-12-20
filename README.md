# Plastome Gene Loss in Parasitic Plants: *Nicotiana* vs. *Cuscuta*

BME355 Introduction to Python · Final Project

## Biological question

Plastids (chloroplasts) carry their own small genome of about 110–130 genes, most of
them needed for photosynthesis. An autotrophic plant like tobacco (*Nicotiana tabacum*)
needs all of them. A parasitic plant like dodder (*Cuscuta*) takes its sugars from a host,
so the photosynthesis genes are no longer under selection and are gradually lost. The
*ndh* genes (NADH dehydrogenase complex) are usually the first to go.

**This project measures that loss with Python**: it downloads complete plastomes from
NCBI, compares their gene content, aligns a marker protein and builds a tree.

## What the program does

1. Downloads complete plastid genomes in GenBank format from NCBI (`Bio.Entrez`) and
   caches them in `data/`, so each file is downloaded only once.
2. Reads every record with `Bio.SeqIO` and extracts the length, GC content, gene names
   and the protein sequences of the marker genes (rbcL, matK, psbA). Genes that GenBank
   marks as pseudogenes (`/pseudo`, `/pseudogene`) are kept apart: a decaying gene is
   not counted as a working one.
3. Compares the gene sets with set operations: which genes are lost compared with
   tobacco, and how many of them are *ndh* genes.
4. Counts the genes per family (ndh, psa, psb, rpo, rps, rpl).
5. Aligns the rbcL protein of all species (`PairwiseAligner`, BLOSUM62) and builds a
   % identity table.
6. Builds a neighbour-joining tree from gene content (Jaccard distance, `Bio.Phylo`).
7. Writes all tables as TSV and all figures as PNG into `results/`.
8. **Variation inside shared genes** (`variation.py`): for `accD`, `rrn16`, `rrn23` and
   `rbcL` the DNA of each species is aligned to the tobacco copy
   (`PairwiseAligner`, global, DNA scores). Every position is classified as identical,
   mismatch (mutation) or gap, insertions are counted separately, and one figure per
   gene shows where the differences are. A gene that is only a pseudogene is still
   aligned and marked `(pseudo)`; a gene that is missing is listed as `absent`.

## Machine learning part (`ml_main.py`)

Research question: *can a model tell a parasitic plant from a photosynthetic one using
only the list of genes in its plastome, and which genes does it rely on?*

1. Plastomes of about 38 species (parasites: *Cuscuta*, *Striga*, *Epifagus*, ...;
   autotrophs: Convolvulaceae, Solanaceae and other flowering plants) are downloaded and
   turned into a table: one row per species, one column per gene, 1 = present, 0 = absent.
2. Split into training species (70%) and test species (30%).
3. `DecisionTreeClassifier` (it writes its own if-else rules) and
   `RandomForestClassifier`, evaluated with accuracy, recall and a confusion matrix.
4. Feature importance shows which genes the forest uses (expected: the *ndh* genes).
5. Harder test: one whole genus is hidden, the model trains on the rest and must
   recognise the hidden genus (e.g. a model that never saw *Striga*).
6. PCA squeezes the gene table to two numbers per species; K-means groups the species
   without seeing the labels.

```bash
pip install -r requirements.txt        # now includes scikit-learn and pandas
python ml_main.py                      # downloads missing plastomes, trains, plots
python ml_main.py --offline            # only the files already in data/
```

Results go to `results/ml/` (`ml_pca.png`, `ml_confusion_forest.png`,
`ml_feature_importance.png`, `ml_decision_tree.png` and TSV tables). Species that NCBI
cannot find are skipped; edit `ML_SPECIES` at the top of `ml_main.py` to change the list.
Note: closely related species have similar plastomes, so a normal split is optimistic.
That is why the genus hold-out test is included.

## Project structure

```
BME355_final_project/
├── main.py                 runs the whole analysis
├── ml_main.py              machine learning: parasite or autotroph?
├── requirements.txt        packages to install
├── README.md
├── plastome/               our own package (one module per job)
│   ├── __init__.py
│   ├── download.py         NCBI access + caching
│   ├── parse.py            GenBank -> Plastome object
│   ├── compare.py          gene sets, alignments, distances, tree
│   ├── plots.py            matplotlib figures
│   ├── report.py           console output + TSV files
│   ├── variation.py        base-by-base comparison of shared genes (accD, rrn16, rrn23)
│   ├── ml.py               gene table, decision tree, random forest, PCA, K-means
│   └── ml_plots.py         ML figures (PCA, confusion matrix, importance, tree)
└── tests/
    ├── make_test_data.py   small artificial GenBank files (for testing only)
    ├── test_plastome.py    19 unit tests, run without internet
    ├── test_variation.py   15 unit tests for the gene comparison
    └── test_ml.py          13 unit tests for the machine learning part
```

## How to run

```bash
python -m venv bme355_env
source bme355_env/bin/activate          # Windows: bme355_env\Scripts\activate
pip install -r requirements.txt
```

Open `plastome/download.py` and write your own e-mail address in `Entrez.email`
(NCBI asks every user to identify themselves). Then:

```bash
python main.py              # first run: downloads the plastomes (internet needed)
python main.py --offline    # later runs: uses the files already in data/
python -m unittest discover tests -v    # run the tests
```

To compare other species, edit the `SPECIES` dictionary at the top of `main.py`.

## Output (in `results/`)

| File | Content |
|---|---|
| `overview.tsv` | size, GC %, number of genes and ndh genes per species |
| `lost_genes.tsv` | genes each species lost compared with tobacco |
| `gene_presence.tsv` | gene × species matrix (1 = present, 0 = absent) |
| `identity_rbcL.tsv` | pairwise rbcL protein identity |
| `gene_content_tree.nwk` | the tree in Newick format |
| `variation_summary.tsv` | per gene and species: identity %, mismatches, gap bases, insertions |
| `variation_positions.tsv` | every mismatch and gap with its position and the two bases |
| `variation_accD.png`, `variation_rrn16.png`, `variation_rrn23.png`, `variation_rbcL.png` | where each gene differs from tobacco, base by base |
| `size_and_genes.png` | genome size and gene number, autotrophs vs parasites |
| `gene_families.png` | genes kept in each family (ndh, psa, psb, rpo, rps, rpl) |
| `ndh_heatmap.png` | presence/absence of every ndh gene |
| `identity_rbcL.png` | heat map of rbcL identity |
| `gene_content_tree.png` | neighbour-joining tree from gene content |

## Course topics used

| Lecture | Where in this project |
|---|---|
| 2 – Basics: data types, collections | sets for gene content, dicts for species, dataclass |
| 3 – Control & logic | loops over features, `try/except` around network calls |
| 4 – Functions | small single-purpose functions with docstrings, default arguments |
| 5–6 – Files | GenBank cache, TSV writing, `os.path`, `os.makedirs` |
| 7 – Modules & best practices | own package, `__init__.py`, `requirements.txt`, venv, PEP 8, unit tests |
| 8–9 – Biopython | `Entrez`, `SeqIO`, `gc_fraction`, `PairwiseAligner`, BLOSUM62, `Phylo` NJ tree |

## Limitations

* Gene names in GenBank files are not consistent between submitters. For example,
  the same tRNA gene is written `trnH-GUG`, `tRNA-His (GUG)` or just `trnH`, and the
  tobacco reference gives its rRNA genes only a product name ("16S ribosomal RNA").
  `parse.clean_gene_name()` and `parse.feature_gene_name()` bring these to one form.
  Because the tobacco reference has no anticodons, tRNA genes are compared per
  amino acid (`trnL`), not per anticodon (`trnL-CAA`, `trnL-UAA`, ...).
* Pseudogenes are recognised only when the submitter marked them with `/pseudo` or
  `/pseudogene`. A broken gene annotated as a normal gene would still be counted
  as present.
* Gene content is only one measure of reduction; a full study would also look at
  pseudogenisation and substitution rates.
* NCBI search results can change over time, so the exact accessions are listed in
  `overview.tsv` for reproducibility.
