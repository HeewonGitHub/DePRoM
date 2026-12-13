# DePRoM

**DePRoM: Decoding Phenotype-Associated Regulatory Modules through Joint Network Modeling**

---

## Overview

This repository provides an R implementation of **DePRoM**, a method for identifying gene regulatory modules associated with a phenotype. DePRoM jointly estimates a gene regulatory network and phenotype-prediction coefficients while incorporating prior biological interaction information.

The analysis evaluates candidate modules in two stages: structural coherence is assessed using a degree-corrected network statistic and permutation test, and phenotype association is assessed by prediction error on an independent test set.

---

## Repository Structure

```text
DePRoM/
├── README.md
├── sampleR_DePRoM.R
├── EXP.csv          # User-provided gene expression matrix
└── Phenotype.csv    # User-provided phenotype data
```

The expression and phenotype files are input data and are not included in this repository. The script retrieves the BioPlex interaction network through `OmnipathR` when it runs.

---

## DePRoM Workflow

```text
Gene expression and phenotype data
                 ↓
Sample ID matching and 70:30 training/test split
                 ↓
BioPlex prior network and Louvain regulator groups
                 ↓
Joint estimation of regulatory coefficients and phenotype effects
                 ↓
Regulatory module detection and structural significance test
                 ↓
Phenotype association test on the independent test set
```

---

## Software Requirements

The analysis is implemented in **R** and uses the following packages:

```r
install.packages(c("OmnipathR", "dplyr", "HDeconometrics", "igraph"))
```

The script also requires an internet connection at runtime to retrieve the BioPlex interaction data through `OmnipathR`.

---

## Input Data

Place `EXP.csv` and `Phenotype.csv` in the working directory from which the script is run.

- **`EXP.csv`**: the first column contains sample IDs; all remaining columns contain numeric gene expression values. Column names must be unique gene names.
- **`Phenotype.csv`**: the first column contains the same sample IDs; the remaining data must contain exactly one numeric phenotype column.

Sample IDs must be unique and identical across the two files. The script reorders phenotype rows to match the expression matrix before splitting the data. Missing or non-numeric values cause the script to stop.

Example layout:

```text
EXP.csv
sample_id,GENE1,GENE2,GENE3
Sample1,1.2,0.7,2.1
Sample2,0.9,1.4,1.8
```

```text
Phenotype.csv
sample_id,phenotype
Sample1,0.35
Sample2,0.62
```

---

## Running the Example

Run the analysis from R:

```r
source("sampleR_DePRoM.R")
```

or from a terminal:

```bash
Rscript sampleR_DePRoM.R
```

The script randomly assigns 70% of samples to the training set and 30% to the test set. To make the split and permutation results reproducible, set a seed before running the script:

```r
set.seed(1234)
source("sampleR_DePRoM.R")
```

---

## Parameter Settings

The four regularization parameters are defined in the parameter-grid section of `sampleR_DePRoM.R`. In the supplied script, each grid currently contains one candidate value (`lambda1 = 10`, `lambda2 = 10`, `lambda3 = 1`, and `lambda4 = 10`), so one parameter combination is fitted. To evaluate three candidates for each parameter, define each grid with three values; `expand.grid()` will then generate 81 combinations.

For each combination, the script calculates training-set mean squared error and retains the fit with the smallest value.

---

## Module Significance Assessment

### Structural significance

Nonzero estimated regulatory coefficients define a binary directed network. The script converts this network to an undirected graph to identify modules with the Louvain algorithm. For each module, it calculates a degree-corrected structural coherence statistic and compares it with values from random gene sets of the same size.

The number of structural permutations is controlled by `B_PERM` (default: 200). The script reports permutation p-values and Benjamini–Hochberg adjusted FDR values in `Q_results`. Candidate modules for the phenotype-association step are selected using the unadjusted structural permutation p-value threshold of 0.05.

### Phenotype association

For each structurally selected module, the script predicts phenotype values in the held-out test set and compares the observed mean squared error with errors from permuted test phenotypes. The number of phenotype permutations is controlled by `OMEGA` (default: 199). Module-level results, including permutation p-values and BH-adjusted FDR values, are stored in `phen_results`.

---

## Main Output Objects

| Object | Description |
|---|---|
| `BETA_hat` | Estimated gene regulatory coefficient matrix for the selected parameter combination |
| `THETA_hat` | Estimated phenotype-prediction coefficients |
| `theta0_hat` | Estimated phenotype-prediction intercept |
| `Ahat` | Binary adjacency matrix of the estimated regulatory network |
| `Q_results` | Module sizes, structural coherence statistics, permutation p-values, and FDR values |
| `phen_results` | Test-set prediction errors and phenotype-association permutation results |

The script prints `phen_results` at the end of the analysis. The other objects remain available in the R session.

---

## Citation

If you use this code, please cite the associated DePRoM manuscript:

> Park H, Miyano S. **DePRoM: Decoding Phenotype-Associated Regulatory Modules through Joint Network Modeling.**

Bibliographic details will be updated when available.

---

## Contact

**Heewon Park**  
School of Mathematics, Statistics and Data Science  
Sungshin Women's University  
Email: heewonn.park@gmail.com
