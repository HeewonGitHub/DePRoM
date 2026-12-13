# DePRoM

**DePRoM: Decoding Phenotype-Associated Regulatory Modules through Joint Network Modeling**

---

## Overview

This repository provides the R implementation of **DePRoM**, a method for identifying phenotype-associated gene regulatory modules. DePRoM jointly estimates regulatory relationships and phenotype-prediction coefficients while incorporating prior biological interaction information.

The analysis evaluates candidate modules in two stages. Structural coherence is assessed with a degree-corrected network statistic and a permutation test. Phenotype association is then evaluated using prediction error on an independent test set.

---

## Repository Structure

```text
DePRoM/
├── README.md
├── sampleR_DePRoM.R
├── EXP.csv          # User-provided gene expression matrix
└── Phenotype.csv    # User-provided phenotype data
```

The expression and phenotype files are inputs and are not included in the repository. The script retrieves the BioPlex interaction network through `OmnipathR` at runtime.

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

An internet connection is required at runtime to retrieve the BioPlex interaction data through `OmnipathR`.

---

## Running the Example

Place `EXP.csv` and `Phenotype.csv` in the working directory, then run the analysis from R:

```r
source("sampleR_DePRoM.R")
```

or from a terminal:

```bash
Rscript sampleR_DePRoM.R
```

---

## Input Data Format

- **`EXP.csv`**: the first column contains sample IDs; remaining columns contain numeric expression values. Gene names must be unique.
- **`Phenotype.csv`**: the first column contains sample IDs; the remaining data must contain exactly one numeric phenotype column.
- Sample IDs must be unique and identical in both files. The script aligns the phenotype rows to the expression matrix before creating the training/test split.
- Missing or non-numeric values cause the script to stop.

Example:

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

# Complete DePRoM Analysis Code

The following sections reproduce the supplied `sampleR_DePRoM.R` script in order. Run the sections sequentially from top to bottom.

## Required R packages and settings

```r
# DePRoM: phenotype-associated regulatory module analysis
# Prepare EXP.csv and Phenotype.csv as described in Step 1 before running.

# -----------------------------------------------------------------------------
# Packages and global settings
# -----------------------------------------------------------------------------
library(OmnipathR)
library(dplyr)
library(HDeconometrics)  # Provides ic.glmnet()

EPS <- 1e-8
TOL <- 1e-2
MAXIT <- 100
OMEGA <- 199   # Number of phenotype permutations
B_PERM <- 200  # Number of structural permutations


# -----------------------------------------------------------------------------
```

---

## Step 1

```r
# Step 1. Read data, validate sample IDs, and create training/test sets
# -----------------------------------------------------------------------------
# Expected file layout:
#   EXP.csv:       first column = sample ID; remaining columns = genes
#   Phenotype.csv: first column = sample ID; one remaining column = phenotype
EXP <- as.matrix(read.csv(
  "EXP.csv", row.names = 1, check.names = FALSE
))
Phenotype <- as.matrix(read.csv(
  "Phenotype.csv", row.names = 1, check.names = FALSE
))

# Confirm that sample IDs are present, unique, and shared by both files.
if (is.null(rownames(EXP)) || is.null(rownames(Phenotype))) {
  stop("Both input files must contain sample IDs in the first column.")
}
if (anyDuplicated(rownames(EXP))) {
  stop("Duplicate sample IDs found in EXP.csv.")
}
if (anyDuplicated(rownames(Phenotype))) {
  stop("Duplicate sample IDs found in Phenotype.csv.")
}
if (!setequal(rownames(EXP), rownames(Phenotype))) {
  stop("Sample IDs do not match between EXP.csv and Phenotype.csv.")
}

# Reorder the phenotype rows to match the expression matrix.
Phenotype <- Phenotype[rownames(EXP), , drop = FALSE]
if (!identical(rownames(EXP), rownames(Phenotype))) {
  stop("Could not align the sample order in the input files.")
}
if (ncol(Phenotype) != 1L) {
  stop("Phenotype.csv must contain exactly one phenotype column.")
}
if (anyDuplicated(colnames(EXP))) {
  stop("Duplicate gene names found in EXP.csv.")
}

storage.mode(EXP) <- "numeric"
storage.mode(Phenotype) <- "numeric"
if (anyNA(EXP) || anyNA(Phenotype)) {
  stop("Missing or non-numeric values found in the input data.")
}

# Randomly split samples: 70% for model fitting and 30% for testing.
sample_ids <- rownames(EXP)
train_ids <- sample(sample_ids, floor(0.7 * length(sample_ids)))
test_ids <- setdiff(sample_ids, train_ids)

EXP_tr <- EXP[train_ids, , drop = FALSE]
EXP_ts <- EXP[test_ids, , drop = FALSE]
z_tr <- Phenotype[train_ids, , drop = FALSE]
z_ts <- Phenotype[test_ids, , drop = FALSE]
gene_names <- colnames(EXP_tr)


# -----------------------------------------------------------------------------
```

---

## Step 2

```r
# Step 2. Retrieve the prior interaction network and define regulator groups
# -----------------------------------------------------------------------------
# BioPlex interactions provide the prior network used for community detection
# and for restricting the correlation-weighted network in Step 4.
PPI0 <- OmnipathR::bioplex_all(unique = TRUE)
PPI <- unique(data.frame(
  gene1 = PPI0$SymbolA,
  gene2 = PPI0$SymbolB
))

ppi_edges <- PPI |>
  dplyr::filter(
    !is.na(gene1), !is.na(gene2),
    gene1 %in% gene_names,
    gene2 %in% gene_names,
    gene1 != gene2
  ) |>
  dplyr::transmute(
    from = pmin(gene1, gene2),
    to = pmax(gene1, gene2)
  ) |>
  dplyr::distinct()

if (nrow(ppi_edges) == 0L) {
  ppi_edges <- data.frame(from = character(0), to = character(0))
}

ppi_graph <- igraph::graph_from_data_frame(
  d = ppi_edges,
  directed = FALSE,
  vertices = data.frame(name = as.character(gene_names))
)

# Use Louvain communities as regulator groups. If no PPI edges are available,
# assign each gene to its own group.
if (igraph::ecount(ppi_graph) > 0L) {
  membership <- igraph::membership(igraph::cluster_louvain(ppi_graph))
  group_all <- as.integer(factor(membership[gene_names]))
} else {
  group_all <- seq_along(gene_names)
}
names(group_all) <- gene_names


# -----------------------------------------------------------------------------
```

---

## Step 3

```r
# Step 3. Initialize the regulatory network and phenotype prediction model
# -----------------------------------------------------------------------------
# Initialize each target-gene regression with BIC-selected lasso estimates.
p <- ncol(EXP_tr)
B0 <- matrix(0, nrow = p, ncol = p,
             dimnames = list(gene_names, gene_names))

for (target_idx in seq_len(p)) {
  regulator_idx <- setdiff(seq_len(p), target_idx)
  if (length(regulator_idx) == 0L) next

  target_values <- EXP_tr[, target_idx]
  if (all(target_values == 0)) next

  lasso_fit <- HDeconometrics::ic.glmnet(
    scale(EXP_tr[, regulator_idx, drop = FALSE], center = FALSE, scale = FALSE),
    scale(target_values, center = FALSE, scale = FALSE),
    crit = "bic"
  )
  B0[regulator_idx, target_idx] <- stats::coef(lasso_fit)[-1]
}

# Initialize phenotype-prediction coefficients using the fitted network.
initial_lasso <- HDeconometrics::ic.glmnet(
  scale(EXP_tr %*% B0, center = FALSE, scale = FALSE),
  z_tr,
  crit = "bic"
)
THETA_init <- as.numeric(stats::coef(initial_lasso)[-1])
theta0_init <- as.numeric(stats::coef(initial_lasso)[1])

# The current grids contain one value per tuning parameter.
# Set length.out = 3 for each grid to evaluate 81 combinations.
LAMBDA1_GRID <- seq(10, 100, length.out = 1)
LAMBDA2_GRID <- seq(10, 100, length.out = 1)
LAMBDA3_GRID <- seq(1, 10, length.out = 1)
LAMBDA4_GRID <- seq(10, 100, length.out = 1)

PARAMS <- expand.grid(
  lambda1 = LAMBDA1_GRID,
  lambda2 = LAMBDA2_GRID,
  lambda3 = LAMBDA3_GRID,
  lambda4 = LAMBDA4_GRID
)
n_models <- nrow(PARAMS)


BETA_T <- array(0, dim = c(p, p, n_models),
                dimnames = list(gene_names, gene_names, NULL))
THETA_T <- matrix(0, nrow = p, ncol = n_models)
THETA0_T <- numeric(n_models)
TRAIN_MSE <- numeric(n_models)

soft_threshold <- function(x, threshold) {
  sign(x) * pmax(abs(x) - threshold, 0)
}


# -----------------------------------------------------------------------------
```

---

## Step 4

```r
# Step 4. Jointly estimate the regulatory network and phenotype model
# -----------------------------------------------------------------------------
for (model_idx in seq_len(n_models)) {
  lambda1 <- PARAMS$lambda1[model_idx]
  lambda2 <- PARAMS$lambda2[model_idx]
  lambda3 <- PARAMS$lambda3[model_idx]
  lambda4 <- PARAMS$lambda4[model_idx]

  BETA <- B0
  THETA <- THETA_init
  theta0 <- theta0_init

  # Construct a nonnegative, correlation-weighted PPI network using training
  # samples only. PPI edges with zero/undefined correlation receive zero weight.
  W_ppi <- as.matrix(igraph::as_adjacency_matrix(
    ppi_graph, attr = NULL, sparse = FALSE
  ))
  W_ppi <- W_ppi[gene_names, gene_names, drop = FALSE]

  C <- stats::cor(
    EXP_tr[, gene_names, drop = FALSE],
    method = "pearson",
    use = "pairwise.complete.obs"
  )
  C <- C[gene_names, gene_names, drop = FALSE]
  C[!is.finite(C)] <- 0

  W <- W_ppi * abs(C)
  diag(W) <- 0
  d <- rowSums(W)

  converged <- FALSE

  for (iter in seq_len(MAXIT)) {
    BETA_old <- BETA
    THETA_old <- THETA
    theta0_old <- theta0

    # 4a. Coordinate updates for regulatory coefficients (BETA).
    for (target_idx in seq_len(p)) {
      regulator_names <- gene_names[-target_idx]
      if (length(regulator_names) == 0L) next

      X <- EXP_tr[, regulator_names, drop = FALSE]
      y <- EXP_tr[, target_idx]
      target_name <- gene_names[target_idx]
      group_id <- as.integer(factor(group_all[regulator_names]))
      names(group_id) <- regulator_names

      for (reg_idx in seq_len(ncol(X))) {
        regulator_name <- regulator_names[reg_idx]
        x_l <- X[, reg_idx]
        theta_j <- THETA[target_idx]

        beta <- BETA[regulator_names, target_name]
        beta_without_l <- beta
        beta_without_l[reg_idx] <- 0
        y_without_l <- drop(X %*% beta_without_l)

        BETA_without_jl <- BETA
        BETA_without_jl[regulator_name, target_name] <- 0
        z_without_jl <- drop(
          theta0 + (EXP_tr %*% BETA_without_jl) %*% THETA
        )

        score <- sum(theta_j * x_l * (z_tr - z_without_jl)) +
          sum(x_l * (y - y_without_l))
        numerator <- soft_threshold(score, lambda1 / 2)

        same_group <- group_id == group_id[reg_idx]
        group_size <- sum(same_group)
        group_norm <- sqrt(sum(beta[same_group]^2) + EPS^2)
        denominator <- (1 + theta_j^2) * sum(x_l^2) +
          lambda2 * sqrt(group_size) / (2 * group_norm)

        BETA[regulator_name, target_name] <- numerator / denominator
      }
    }

    # 4b. Coordinate updates for phenotype-prediction coefficients (THETA).
    Yhat <- EXP_tr %*% BETA
    for (target_idx in seq_len(p)) {
      eta_j <- Yhat[, target_idx]
      z_without_j <- theta0 + drop(Yhat %*% THETA) -
        THETA[target_idx] * eta_j
      linear_term <- sum(eta_j * (z_tr - z_without_j))

      neighbors <- which(W[, target_idx] != 0 & seq_len(p) != target_idx)
      network_term <- if (d[target_idx] > 0 && length(neighbors) > 0L) {
        lambda4 * sum(
          abs(THETA[neighbors]) * W[neighbors, target_idx] /
            sqrt(d[neighbors] * d[target_idx])
        )
      } else {
        0
      }

      graph_term <- if (d[target_idx] > 0) {
        lambda4 * (1 - W[target_idx, target_idx] / d[target_idx])
      } else {
        0
      }

      numerator <- soft_threshold(linear_term + network_term, lambda3 / 2)
      denominator <- sum(eta_j^2) + graph_term
      THETA[target_idx] <- if (denominator > 0) {
        numerator / denominator
      } else {
        0
      }
    }

    # 4c. Update the intercept and check relative changes for convergence.
    Yhat <- EXP_tr %*% BETA
    theta0 <- mean(z_tr - drop(Yhat %*% THETA))

    delta_BETA <- norm(BETA - BETA_old, type = "F") /
      (1 + norm(BETA_old, type = "F"))
    delta_THETA <- sqrt(sum((THETA - THETA_old)^2)) /
      (1 + sqrt(sum(THETA_old^2)))
    delta_theta0 <- abs(theta0 - theta0_old) / (1 + abs(theta0_old))
    delta <- max(delta_BETA, delta_THETA, delta_theta0)

    if (delta < TOL) {
      converged <- TRUE
      break
    }
  }

  # Save this parameter setting's fitted coefficients and training error.
  BETA_T[, , model_idx] <- BETA
  THETA_T[, model_idx] <- THETA
  THETA0_T[model_idx] <- theta0
  TRAIN_MSE[model_idx] <- mean((z_tr - EXP_tr %*% BETA %*% THETA)^2)
}

# Select the parameter setting with the smallest training-set mean squared error.
selected_idx <- which.min(TRAIN_MSE)
BETA_hat <- BETA_T[, , selected_idx]
THETA_hat <- THETA_T[, selected_idx]
theta0_hat <- THETA0_T[selected_idx]


# -----------------------------------------------------------------------------
```

---

## Step 5

```r
# Step 5. Identify network modules and assess structural significance
# -----------------------------------------------------------------------------
# Convert nonzero estimated regulatory coefficients to a binary directed graph.
Ahat <- 1L * (BETA_hat != 0)
diag(Ahat) <- 0L
if (sum(Ahat) == 0L) {
  stop("No edges were found in the estimated network.")
}

# Use an undirected version of the estimated network to identify modules.
A_und <- 1L * ((Ahat + t(Ahat)) > 0)
g_B <- igraph::graph_from_adjacency_matrix(
  A_und, mode = "undirected", diag = FALSE
)
membership_B <- igraph::membership(igraph::cluster_louvain(g_B))
modules_B <- split(names(membership_B), membership_B)

# Calculate degree-corrected structural coherence for each module.
m_hat <- sum(Ahat)
k_out <- rowSums(Ahat)
k_in <- colSums(Ahat)

Q_module <- function(M) {
  R_M <- intersect(M, rownames(Ahat))
  T_M <- intersect(M, colnames(Ahat))
  observed <- sum(Ahat[R_M, T_M, drop = FALSE])
  expected <- sum(outer(k_out[R_M], k_in[T_M])) / m_hat
  (observed - expected) / m_hat
}

Q_results <- data.frame(
  module = names(modules_B),
  size = lengths(modules_B),
  Q_obs = vapply(modules_B, Q_module, numeric(1))
)

# Permute gene sets while preserving each observed module's size.
module_names <- names(modules_B)
obs_Q <- Q_results$Q_obs[match(module_names, Q_results$module)]
Q_perm <- matrix(
  NA_real_, nrow = B_PERM, ncol = length(modules_B),
  dimnames = list(NULL, module_names)
)

for (b in seq_len(B_PERM)) {
  for (q in seq_along(modules_B)) {
    M_perm <- sample(gene_names, size = length(modules_B[[q]]))
    Q_perm[b, q] <- Q_module(M_perm)
  }
}

Q_results$p_perm <- vapply(seq_along(modules_B), function(q) {
  (1 + sum(Q_perm[, q] >= obs_Q[q])) / (B_PERM + 1)
}, numeric(1))
Q_results$FDR <- p.adjust(Q_results$p_perm, method = "BH")


# -----------------------------------------------------------------------------
```

---

## Step 6

```r
# Step 6. Assess module association with phenotype on the independent test set
# -----------------------------------------------------------------------------
# Select modules using the unadjusted structural permutation p-value threshold.
sig_ids <- Q_results$module[
  !is.na(Q_results$p_perm) & Q_results$p_perm < 0.05
]
sig_modules <- modules_B[sig_ids]

if (length(sig_modules) == 0L) {
  phen_results <- data.frame(
    module = NA_character_,
    L_obs = NA_real_,
    mean_L_perm = NA_real_,
    p_phen = NA_real_,
    FDR_phen = NA_real_,
    status = "No structurally significant modules"
  )
} else {
  names(THETA_hat) <- gene_names
  module_pred <- vector("list", length(sig_modules))
  names(module_pred) <- names(sig_modules)

  phen_results <- data.frame(
    module = names(sig_modules),
    L_obs = NA_real_,
    mean_L_perm = NA_real_,
    p_phen = NA_real_,
    FDR_phen = NA_real_,
    status = "Tested"
  )

  for (q in seq_along(sig_modules)) {
    M <- sig_modules[[q]]
    R_M <- intersect(M, colnames(EXP_ts))
    T_M <- intersect(M, colnames(BETA_hat))

    zhat_M <- theta0_hat + drop(
      EXP_ts[, R_M, drop = FALSE] %*%
        BETA_hat[R_M, T_M, drop = FALSE] %*%
        THETA_hat[T_M]
    )
    module_pred[[q]] <- zhat_M

    L_obs <- mean((z_ts - zhat_M)^2)
    L_perm <- replicate(OMEGA, {
      z_perm <- sample(z_ts)
      mean((z_perm - zhat_M)^2)
    })

    # One-sided test: a module is significant when its observed test error is
    # smaller than the errors obtained after permuting the test phenotypes.
    phen_results$L_obs[q] <- L_obs
    phen_results$mean_L_perm[q] <- mean(L_perm)
    phen_results$p_phen[q] <-
      (1 + sum(L_perm <= L_obs)) / (OMEGA + 1)
  }

  phen_results$FDR_phen <- p.adjust(phen_results$p_phen, method = "BH")
}

# Print module-level phenotype association results.
print(phen_results)
```

---

## Main Output Objects

| Object | Description |
|---|---|
| `BETA_hat` | Estimated regulatory coefficient matrix for the selected parameter combination |
| `THETA_hat` | Estimated phenotype-prediction coefficients |
| `theta0_hat` | Estimated phenotype-prediction intercept |
| `Ahat` | Binary adjacency matrix of the estimated regulatory network |
| `Q_results` | Module sizes, structural coherence statistics, permutation p-values, and BH-adjusted FDR values |
| `phen_results` | Test-set prediction errors and phenotype-association permutation results |

The script prints `phen_results` at the end. Other objects remain available in the R session.

---

## Parameter Grid

The supplied script currently uses one candidate value for each regularization parameter (`lambda1 = 10`, `lambda2 = 10`, `lambda3 = 1`, and `lambda4 = 10`), so it fits one parameter combination. Setting `length.out = 3` for each of the four grids creates 81 combinations. The script selects the combination with the lowest training-set mean squared error.

---

## Permutation Settings

`B_PERM` controls the structural permutation test (default: 200), and `OMEGA` controls the phenotype permutation test (default: 199). Structural modules are selected for phenotype testing using an unadjusted structural permutation p-value threshold of 0.05; BH-adjusted structural FDR values are also reported in `Q_results`.

---

## Reproducibility

The script uses random sample splitting, Louvain community detection, and permutation sampling. To make a run reproducible, set a seed before sourcing the script:

```r
set.seed(1234)
source("sampleR_DePRoM.R")
```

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
