# ============================================================
# Simulation for Basic vs Weighted Batch prediction sets
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(parallel)
})

set.seed(123)

# -----------------------------
# User-chosen simulation settings
# -----------------------------
alpha <- 0.10
n_total_cal <- 40
n_train <- 20
n_cal <- 20
n_test_grid <- c(2, 5, 10, 15)

# Designed to finish in roughly 5-10 minutes on a laptop.
N_SIM <- 900
B_batch <- 3500
block_size <- 50
batch_draw_size <- 300

output_dir <- "R_files/simulation_outputs"
plot_dir <- "PDF_images"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# Data-generating parameters
# -----------------------------
d <- 4
Sigma <- matrix(
  c(1.0, 0.3, 0.2, 0.1,
    0.3, 1.0, 0.2, 0.1,
    0.2, 0.2, 1.0, 0.3,
    0.1, 0.1, 0.3, 1.0),
  nrow = d, byrow = TRUE
)

a_vec <- c(1.0, -0.6, 0.7, 0.4)
b_vec <- c(0.20, -0.15, 0.15, 0.10)
sigma_eps <- 1.0

# ------------------------------------------------------------
# Generate iid observations from the joint law of (X,Y,T)
# ------------------------------------------------------------
generate_joint_sample <- function(N) {
  Z <- matrix(rnorm(N * d), nrow = N, ncol = d)
  X <- Z %*% chol(Sigma)
  colnames(X) <- paste0("X", 1:d)

  eps <- rnorm(N, mean = 0, sd = sigma_eps)
  Y <- as.vector(X %*% a_vec + eps)

  pi_star <- pmax(exp(as.vector(X %*% b_vec)), 1.25)
  p_T1 <- pi_star / (1 + pi_star)
  T_ind <- rbinom(N, size = 1, prob = p_T1)

  data.frame(X, Y = Y, T = T_ind, pi_star = pi_star)
}

# ---------------------------------------------------------------------
# Keep sampling until we have exactly 40 observed outcomes T=0
# and n_test missing/test units T=1.
# ---------------------------------------------------------------------
sample_conditioned_data <- function(n_total_cal, n_test) {
  controls_need <- n_total_cal
  treated_need <- n_test
  control_parts <- vector("list", 0)
  treated_parts <- vector("list", 0)

  while (controls_need > 0 || treated_need > 0) {
    dat <- generate_joint_sample(batch_draw_size)
    dat_controls <- dat[dat$T == 0, , drop = FALSE]
    dat_treated <- dat[dat$T == 1, , drop = FALSE]

    if (controls_need > 0 && nrow(dat_controls) > 0) {
      take <- min(controls_need, nrow(dat_controls))
      control_parts[[length(control_parts) + 1]] <- dat_controls[seq_len(take), , drop = FALSE]
      controls_need <- controls_need - take
    }
    if (treated_need > 0 && nrow(dat_treated) > 0) {
      take <- min(treated_need, nrow(dat_treated))
      treated_parts[[length(treated_parts) + 1]] <- dat_treated[seq_len(take), , drop = FALSE]
      treated_need <- treated_need - take
    }
  }

  list(
    control = bind_rows(control_parts),
    test = bind_rows(treated_parts)
  )
}

# ---------------------------------------------------------------------
# Requested fallback root:
# maximum mean of n_test outcomes among the total n_total_cal + n_test
# generated outcomes. Used as a positive radius for interval width.
# ---------------------------------------------------------------------
fallback_radius_fun <- function(y_all, m) {
  top_m_mean <- mean(sort(y_all, decreasing = TRUE)[seq_len(m)])
  abs(top_m_mean)
}

# ---------------------------------------------------------------------
# Basic conservative exhaustive cutoff with cached combinations.
# ---------------------------------------------------------------------
basic_cutoff <- function(y_cal, mu_cal, pi_cal, m, alpha, pi_bar, fallback_radius, comb_idx) {
  n <- length(y_cal)
  if (m > n) {
    return(fallback_radius)
  }

  K0 <- ncol(comb_idx)
  K <- choose(n + m, m)

  y_mat <- matrix(y_cal[comb_idx], nrow = m)
  mu_mat <- matrix(mu_cal[comb_idx], nrow = m)
  pi_mat <- matrix(pi_cal[comb_idx], nrow = m)

  score_radius <- abs(colMeans(y_mat) - colMeans(mu_mat))
  weight_prod <- exp(colSums(log(pi_mat)))

  total_weight <- sum(weight_prod)
  penalty <- (K - K0) * (pi_bar^m) * (1 - alpha)

  ord <- order(score_radius)
  sorted_scores <- score_radius[ord]
  sorted_weights <- weight_prod[ord]
  cum_weight <- cumsum(sorted_weights)
  criterion <- cum_weight - (1 - alpha) * total_weight - penalty

  idx <- which(criterion >= 0)
  if (length(idx) == 0) {
    return(fallback_radius)
  }
  sorted_scores[min(idx)]
}

# ---------------------------------------------------------------------
# Weighted Batch cutoff
# ---------------------------------------------------------------------
weighted_batch_cutoff <- function(y_cal, mu_cal, pi_cal, m, alpha, B, fallback_radius) {
  n <- length(y_cal)
  probs <- pi_cal / sum(pi_cal)

  idx <- matrix(
    sample.int(n, size = B * m, replace = TRUE, prob = probs),
    nrow = B,
    ncol = m
  )

  y_mat <- matrix(y_cal[idx], nrow = B, ncol = m)
  mu_mat <- matrix(mu_cal[idx], nrow = B, ncol = m)
  score_radius <- abs(rowMeans(y_mat) - rowMeans(mu_mat))

  k_B <- ceiling((B + 1) * (1 - alpha))
  if (k_B > B) {
    return(fallback_radius)
  }
  sort(score_radius, partial = k_B)[k_B]
}

# ---------------------------------------------------------------------
# One full experiment for a fixed n_test
# ---------------------------------------------------------------------
run_one_experiment <- function(n_test, sim_id, comb_cache) {
  dat <- sample_conditioned_data(n_total_cal = n_total_cal, n_test = n_test)
  control <- dat$control
  test <- dat$test

  train_idx <- sample.int(n_total_cal, size = n_train, replace = FALSE)
  cal_idx <- setdiff(seq_len(n_total_cal), train_idx)

  train <- control[train_idx, , drop = FALSE]
  cal <- control[cal_idx, , drop = FALSE]

  fit <- lm(Y ~ X1 + X2 + X3 + X4, data = train)
  mu_cal <- as.numeric(predict(fit, newdata = cal))
  mu_test <- as.numeric(predict(fit, newdata = test))

  y_cal <- cal$Y
  pi_cal <- cal$pi_star

  true_test_mean <- mean(test$Y)
  pred_test_mean <- mean(mu_test)

  y_all <- c(control$Y, test$Y)
  fallback_radius <- fallback_radius_fun(y_all, n_test)

  # Finite-sample working upper bound for pi* on generated data.
  pi_bar <- max(c(control$pi_star, test$pi_star))

  q_basic <- basic_cutoff(
    y_cal = y_cal,
    mu_cal = mu_cal,
    pi_cal = pi_cal,
    m = n_test,
    alpha = alpha,
    pi_bar = pi_bar,
    fallback_radius = fallback_radius,
    comb_idx = comb_cache[[as.character(n_test)]]
  )

  q_wb <- weighted_batch_cutoff(
    y_cal = y_cal,
    mu_cal = mu_cal,
    pi_cal = pi_cal,
    m = n_test,
    alpha = alpha,
    B = B_batch,
    fallback_radius = fallback_radius
  )

  delta <- abs(true_test_mean - pred_test_mean)
  data.frame(
    sim_id = sim_id,
    n_test = n_test,
    method = c("Basic", "Weighted Batch"),
    covered = c(as.integer(delta <= q_basic), as.integer(delta <= q_wb)),
    width = c(2 * q_basic, 2 * q_wb)
  )
}

# ---------------------------------------------------------------------
# Precompute combinations once per n_test
# ---------------------------------------------------------------------
comb_cache <- lapply(
  as.character(n_test_grid),
  function(m) combn(n_cal, as.integer(m), simplify = TRUE)
)
names(comb_cache) <- as.character(n_test_grid)

# ---------------------------------------------------------------------
# Parallel simulation
# ---------------------------------------------------------------------
jobs <- expand.grid(
  n_test = n_test_grid,
  sim_id = seq_len(N_SIM),
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

detected_cores <- suppressWarnings(detectCores(logical = TRUE))
if (is.na(detected_cores) || detected_cores < 1L) {
  sysctl_out <- tryCatch(
    suppressWarnings(system("sysctl -n hw.ncpu 2>/dev/null", intern = TRUE)),
    error = function(e) character(0)
  )
  if (length(sysctl_out) > 0) {
    parsed <- suppressWarnings(as.integer(sysctl_out[1]))
    if (!is.na(parsed) && parsed >= 1L) {
      detected_cores <- parsed
    } else {
      detected_cores <- 1L
    }
  } else {
    detected_cores <- 1L
  }
}
n_cores <- max(1L, detected_cores - 1L)
message("Using ", n_cores, " cores.")
message("Total runs: ", nrow(jobs), " (", N_SIM, " per n_test value).")

results_list <- mclapply(
  seq_len(nrow(jobs)),
  function(i) {
    run_one_experiment(
      n_test = jobs$n_test[i],
      sim_id = jobs$sim_id[i],
      comb_cache = comb_cache
    )
  },
  mc.cores = n_cores,
  mc.set.seed = TRUE
)

results <- bind_rows(results_list)
results$method <- factor(results$method, levels = c("Basic", "Weighted Batch"))
results$n_test <- factor(results$n_test, levels = n_test_grid)

# ---------------------------------------------------------------------
# Compute block-level mean coverage and mean width for boxplots
# ---------------------------------------------------------------------
plot_df <- results %>%
  group_by(n_test, method) %>%
  arrange(sim_id, .by_group = TRUE) %>%
  mutate(block = floor((row_number() - 1) / block_size) + 1) %>%
  group_by(n_test, method, block) %>%
  summarise(
    mean_coverage = mean(covered),
    mean_width = mean(width),
    .groups = "drop"
  )

summary_table <- results %>%
  group_by(n_test, method) %>%
  summarise(
    coverage = mean(covered),
    mean_width = mean(width),
    sd_width = sd(width),
    .groups = "drop"
  )

# ---------------------------------------------------------------------
# Plot 1: boxplots of mean coverage
# ---------------------------------------------------------------------
p_coverage <- ggplot(
  plot_df,
  aes(x = n_test, y = mean_coverage, fill = method)
) +
  geom_boxplot(position = position_dodge(width = 0.75), outlier.alpha = 0.4) +
  geom_hline(yintercept = 1 - alpha, linetype = "dashed") +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = expression(n[test]),
    y = "Mean coverage",
    fill = "Prediction set",
    title = "Mean Coverage: Basic vs Weighted Batch"
  ) +
  theme_bw(base_size = 13)

# ---------------------------------------------------------------------
# Plot 2: boxplots of mean width
# ---------------------------------------------------------------------
p_width <- ggplot(
  plot_df,
  aes(x = n_test, y = mean_width, fill = method)
) +
  geom_boxplot(position = position_dodge(width = 0.75), outlier.alpha = 0.4) +
  labs(
    x = expression(n[test]),
    y = "Mean width",
    fill = "Prediction set",
    title = "Mean Width: Basic vs Weighted Batch"
  ) +
  theme_bw(base_size = 13)

# ---------------------------------------------------------------------
# Save reusable outputs for fast plot regeneration
# ---------------------------------------------------------------------
saveRDS(results, file.path(output_dir, "method_comparison_results.rds"))
saveRDS(plot_df, file.path(output_dir, "method_comparison_plot_data.rds"))
saveRDS(summary_table, file.path(output_dir, "method_comparison_summary.rds"))

write.csv(results, file.path(output_dir, "method_comparison_results.csv"), row.names = FALSE)
write.csv(plot_df, file.path(output_dir, "method_comparison_plot_data.csv"), row.names = FALSE)
write.csv(summary_table, file.path(output_dir, "method_comparison_summary.csv"), row.names = FALSE)

ggsave(
  filename = file.path(plot_dir, "coverage_boxplot_basic_vs_weighted_batch.pdf"),
  plot = p_coverage,
  width = 7,
  height = 5
)
ggsave(
  filename = file.path(plot_dir, "width_boxplot_basic_vs_weighted_batch.pdf"),
  plot = p_width,
  width = 7,
  height = 5
)

message("Saved outputs in ", output_dir, " and ", plot_dir)
print(summary_table)