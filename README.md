# Fast_BCP

`Fast_BCP` contains simulation code for batch conformal-style prediction intervals under covariate-dependent missingness. The repository compares two interval construction procedures:

- `Basic` (combinatorial calibration with weighting and a conservative penalty term),
- `Weighted Batch` (Monte Carlo batch calibration with importance-style sampling).

The experiments are designed to study finite-sample behavior for coverage, interval width, and computational cost under several test-batch sizes and miscoverage levels.

## Problem setup

The core synthetic data model is:

- Covariates: `X_i in R^4`, sampled from a multivariate Gaussian distribution.
- Outcome: `Y_i = a^T X_i + epsilon_i`, with Gaussian noise `epsilon_i`.
- Missingness score:
  - `pi*(X_i) = max(exp(b^T X_i), 1.25)`,
  - `P(T_i = 1 | X_i) = pi*(X_i) / (1 + pi*(X_i))`.

Each replication conditions on:

- exactly `n_total_cal` points with `T=0` (observed outcomes),
- exactly `n_test` points with `T=1` (test/missing outcomes).

Observed points are split into:

- training set (`n_train`) for regression fit `nu_hat(x)`,
- calibration set (`n_cal = n_total_cal - n_train`) for cutoff estimation.

## Targets and nonconformity scores

Two target functionals are implemented:

1. **Mean target**
   - Target: mean of test outcomes.
   - Score: absolute difference between mean test outcomes and mean predicted values.

2. **Median target**
   - Target: median of test outcomes.
   - Score: absolute difference between test median and predicted median.

For each method, this score induces a radius `q`; the prediction interval for the target functional is centered at the corresponding predicted functional with width `2q`.

## Methods implemented

### Basic

- Enumerates all calibration subsets of size `m = n_test` when `m <= n_cal`.
- Computes weighted scores over all subsets.
- Uses a conservative criterion with a penalty involving:
  - `K0 = choose(n_cal, m)`,
  - `K = choose(n_cal + m, m)`,
  - finite-sample upper bound proxy `pi_bar = max(pi*)` in the sampled data.

If no admissible root is found, fallback behavior is used.

### Weighted Batch

- Draws `B_batch` calibration batches of size `m` with replacement,
- Sampling probabilities proportional to calibration `pi*`,
- Uses empirical `(1 - alpha)` quantile of weighted-batch scores.

## Width post-processing rule used in plots

For the `Basic` method (in the alpha-sweep scripts):

- if **no root** is found for a given `(alpha, n_test)` across all replications, plotted mean width is set to `8`,
- if roots are found in some runs, mean width is computed only over root-found runs.

This is a reporting rule for width visualization and summaries.

## Repository structure

- `R_files/`
  - `method_comparison.R`  
    Baseline mean-target simulation and plotting workflow.
  - `method_comparison_alpha_sweep.R`  
    Mean-target alpha sweep (`alpha in {0.1, 0.3}`), with coverage/width plots and computation-time line plots.
  - `median_comparison_alpha_sweep.R`  
    Median-target counterpart of the alpha sweep with the same experiment design.

- `PDF_images/`
  - Stores generated PDF plots,
  - Stores cached `.rds` / `.csv` outputs for fast downstream plotting and analysis.

## Current experiment configuration (alpha-sweep scripts)

- `alpha_grid = c(0.10, 0.30)`
- `n_total_cal = 50`
- `n_train = 30`
- `n_cal = 20`
- `n_test_grid = c(1, 2, 5, 15, 30)`
- `N_SIM = 600` per `(alpha, n_test)`
- `B_batch = 3500`
- `block_size = 50` (boxplots are built from block-level means)

`Basic` is omitted when `n_test > n_cal` (e.g., `n_test = 30`).

## Outputs produced

For each script run, outputs include:

- coverage boxplots (`mean coverage` on y-axis),
- width boxplots (`mean width` on y-axis),
- computation-time line plots (`mean computation time` on y-axis),
- cached simulation tables:
  - raw per-run results,
  - block-level plot data,
  - summary tables,
  - root-found counts for `Basic`.

Median experiment outputs are prefixed with `median_` for easy identification.

## How to run

From repository root:

- Mean alpha sweep:
  - `Rscript "R_files/method_comparison_alpha_sweep.R"`
- Median alpha sweep:
  - `Rscript "R_files/median_comparison_alpha_sweep.R"`

All generated artifacts are written to `PDF_images/`.

## Notes on performance

- Median-based experiments are materially slower than mean-based experiments because median computations are repeated across many batches/subsets and are more expensive than `rowMeans`/`colMeans`.
- Runtime depends strongly on available cores. Scripts use `parallel::mclapply`; in constrained environments execution may effectively run on one core.
