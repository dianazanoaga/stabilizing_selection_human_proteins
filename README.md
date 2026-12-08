# Triangulating genetic and phenotypic signatures of selection across the human plasma proteome

Code - manuscript by **Mihaela-Diana Zanoaga, Théo Cavinato, Thibault Latrille, Orsolya Liska, Tabea Schoeler, Balázs Papp and Zoltán Kutalik** (University of Lausanne, SIB, Unisanté, Biological Research Centre Szeged).

## Overview

We study selection on the circulating levels of 2,923 plasma proteins (UK Biobank Pharma Proteomics Project, Olink) by combining genetic and phenotypic evidence:

1. **Genetic architecture**: whether variants with larger effects on protein levels are rarer, using common variants (LDpred2-auto) and rare loss-of-function burden (maximum-likelihood model).
2. **Contemporary fitness associations**: quadratic regressions of three fitness proxies (number of children, a composite health score, parental longevity) on protein levels, where a concave relationship with an intermediate optimum is expected under stabilizing selection.

The estimates are then compared with each other and with independent measures of evolutionary and functional constraint.

## Repository structure

```
Preprocess/           sample QC, covariates, protein levels and fitness proxies
Regression/           quadratic regressions of fitness proxies on protein levels, and sensitivity analyses
LDpred2/              LDpred2-auto on common variants, and test of symmetric selection on cis-pQTLs
Burden/               likelihood model on rare loss-of-function burden, and sensitivity analyses
Constraint_metrics/   independent constraint measures
Triangulation/        integration of all selection estimates: patterns, concordance and overlap
```

- **`Preprocess/`**: sample selection, covariates, protein levels, and construction of the fitness proxies (health score, parental longevity, number of children), educational attainment and a negative-control phenotype (tea intake).
- **`Regression/`**: quadratic regression of each fitness proxy on each protein and processing of the results (FDR, inferred optimum). Sensitivity analyses: health score rebuilt after removing linear protein–trait effects, covariates included directly in the model, and example fitness curves with linear, quadratic and spline fits.
- **`LDpred2/`**: LDpred2-auto per protein with and without cis variants, and comparison of the two. Test of whether protein-increasing and protein-decreasing minor alleles of cis-pQTLs show the same frequency dependence.
- **`Burden/`**: per-protein gene-burden estimates and maximum-likelihood estimation of the frequency-dependence parameter. Sensitivity analysis correcting burden frequencies for the LoF mutation rate of each gene and excluding the gene encoding the protein.
- **`Constraint_metrics/`**: LASSO R² of each protein on complex traits, human–mouse dN/dS and transcript evolutionary rates. pLI and LOEUF (gnomAD v4.1), ω_A, Gene Damage Index and Moran's I were downloaded or obtained from collaborators.
- **`Triangulation/`**: classification of protein–fitness relationships, direction of selection per method, concordance between methods and with constraint metrics, and overlap of proteins across methods.

## Filters used across analyses

- **LDpred2:** h² > 0.1, p > 0.00025, and h² and p significantly different from 0 (p < 0.05).
- **Quadratic regressions:** inferred optimum within ±1 SD of the protein distribution and h² > 0.1.
- **Burden:** proteins with estimated σ²_G = 0 (α_b not identifiable) are excluded.
- Significance is assessed at nominal p < 0.05 and at FDR < 0.05 (Benjamini–Hochberg).

## Requirements

R (≥ 4.2) with:

- **Analysis:** `bigsnpr`, `glmnet`, `orthologr`, `biomartr`, `Biostrings`, `splines`
- **Data handling:** `data.table`, `dplyr`, `tidyr`, `tibble`, `readr`, `readxl`, `writexl`, `arrow`
- **Plotting:** `ggplot2`, `patchwork`, `gridExtra`, `ggrepel`, `UpSetR`, `scales`

## Citation

If you use this code, please cite:

> Zanoaga M-D, Cavinato T, Latrille T, Liska O, Schoeler T, Papp B, Kutalik Z. *Triangulating genetic and phenotypic signatures of selection across the human plasma proteome.* 

## Contact

Mihaela-Diana Zanoaga, Department of Computational Biology, University of Lausanne.
email: mihaeladiana.zanoaga@unil.ch
