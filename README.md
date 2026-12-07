# Bioinformatics in Python

[![Python project tests](https://github.com/Daniello333/BioinformaticsProject/actions/workflows/python-tests.yml/badge.svg)](https://github.com/Daniello333/BioinformaticsProject/actions/workflows/python-tests.yml)

Five small projects exploring core algorithms in sequence analysis, variant interpretation, RNA-seq statistics, phylogenetics and machine learning. Each folder contains sample data, a runnable demo and unit tests.

## Projects

| Project | Topics |
| --- | --- |
| [`sequence-analysis-toolkit`](sequence-analysis-toolkit/) | FASTA parsing, GC content, ORFs and pairwise sequence alignment |
| [`variant-calling-analysis`](variant-calling-analysis/) | VCF parsing, variant classification and Ti/Tv statistics |
| [`rna-seq-expression-analysis`](rna-seq-expression-analysis/) | CPM normalization, differential-expression testing, FDR correction and volcano plots |
| [`phylogenetic-tree-builder`](phylogenetic-tree-builder/) | Sequence distances, UPGMA, Neighbor-Joining and Newick output |
| [`ml-genomics-classifier`](ml-genomics-classifier/) | Genotype simulations, logistic regression, random forests and feature importance |

## Run a demo

Use Python 3.10+ and install the dependencies listed in the chosen project folder:

~~~bash
cd sequence-analysis-toolkit
python -m pip install -r requirements.txt
python demo.py
python -m pytest -q tests/
~~~

Each project provides its own `README.md` and `requirements.txt`; switch directories to try a different example. Included datasets are small synthetic or illustrative inputs, not evidence of performance on clinical or population data.

## Larger research projects

The [`cellscope-ml/`](cellscope-ml/) and [`prm-targeted-proteomics/`](prm-targeted-proteomics/) directories contain individual method examples retained alongside these exercises. The full projects live in separate repositories:

- **[CellScope ML](https://github.com/Daniello333/cellscope-ml):** scRNA-seq annotation, Streamlit application and Python tests.
- **[PRM Targeted Proteomics](https://github.com/Daniello333/prm-targeted-proteomics):** five-stage R workflow and selected mass-spectrometry analysis outputs.

**Author:** Daniel Drabik
