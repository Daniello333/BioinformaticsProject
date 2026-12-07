# PRM Targeted Proteomics — method examples

This folder contains two stand-alone files with functions used in peptide and precursor planning:

- [`selected_prm_methods.R`](selected_prm_methods.R) — peptide mass with fixed cysteine carbamidomethylation, precursor charge-state m/z, trypsin/Lys-C digestion (as implemented in the thesis), and gradient-to-gradient iRT transfer.
- [`test_selected_prm_methods.R`](test_selected_prm_methods.R) — basic checks for these functions.

```bash
cd prm-targeted-proteomics
Rscript test_selected_prm_methods.R
```

The [PRM Targeted Proteomics repository](https://github.com/Daniello333/prm-targeted-proteomics) contains all five R analysis scripts, results summaries and input documentation. The original experimental data and DIA-NN reports are external and required for a full rerun.

The thesis candidate lists covered **596 / 741** panel proteins at baseline and **609 / 741** after adding eligible 60-minute evidence. The reported 30-minute RT transfer MAE is approximately **0.333 minutes**. These figures are taken from the thesis analysis, not recalculated by the method examples in this folder.

**Related:** [PRM research summary](https://github.com/Daniello333/Daniello333/blob/main/projects/prm-proteomics.md).

**Author:** Daniel Drabik · Jagiellonian University
