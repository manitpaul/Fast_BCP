# ============================================================
# Simulation for Basic vs Weighted Batch prediction sets
# Target/statistic: median on test points
# Alpha sweep: 0.1 and 0.3
# n_test grid: 1, 2, 5, 15, 30
# For n_test = 30, only Weighted Batch is reported.
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(parallel)
})

set.seed(123)

# -----------------------------
# Simulation settings
# -----------------------------
alpha_grid <- c(0.10, 0.30)
n_total_cal <- 50
n_train <- 30
n_cal <- n_total_cal - n_train
n_test_grid <- c(1, 2, 5, 15, 30)

# Tuned for practical runtime.
N_SIM <- 600
B_batch <- 3500
block_size <- 50
batch_draw_size <- 300

output_dir <- "PDF_images"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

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

fallback_radius_fun <- function(y_all, m) {
  top_m_mean <- mean(sort(y_all, decreasing = TRUE)[seq_len(m)])
  abs(top_m_mean)
}

basic_cutoff <- function(y_cal, mu_cal, pi_cal, m, alpha, pi_bar, fallback_radius, comb_idx) {
  n <- length(y_cal)
  if (m > n) {
    return(list(q = fallback_radius, root_found = FALSE))
  }

  K0 <- ncol(comb_idx)
  K <- choose(n + m, m)

  y_mat <- matrix(y_cal[comb_idx], nrow = m)
  mu_mat <- matrix(mu_cal[comb_idx], nrow = m)
  pi_mat <- matrix(pi_cal[comb_idx], nrow = m)

  # Median-based non-conformity score:
  # | median(Y_batch) - median(nu_hat(X_batch)) |
  y_medians <- apply(y_mat, 2, median)
  mu_medians <- apply(mu_mat, 2, median)
  score_radius <- abs(y_medians - mu_medians)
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
    return(list(q = fallback_radius, root_found = FALSE))
  }
  list(q = sorted_scores[min(idx)], root_found = TRUE)
}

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
  y_medians <- apply(y_mat, 1, median)
  mu_medians <- apply(mu_mat, 1, median)
  score_radius <- abs(y_medians - mu_medians)

  k_B <- ceiling((B + 1) * (1 - alpha))
  if (k_B > B) {
    return(fallback_radius)
  }
  sort(score_radius, partial = k_B)[k_B]
}

run_one_experiment <- function(alpha, n_test, sim_id, comb_cache) {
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
  true_test_median <- median(test$Y)
  pred_test_median <- median(mu_test)

  y_all <- c(control$Y, test$Y)
  fallback_radius <- fallback_radius_fun(y_all, n_test)
  pi_bar <- max(c(control$pi_star, test$pi_star))

  wb_start <- unname(proc.time()[["elapsed"]])
  q_wb <- weighted_batch_cutoff(
    y_cal = y_cal,
    mu_cal = mu_cal,
    pi_cal = pi_cal,
    m = n_test,
    alpha = alpha,
    B = B_batch,
    fallback_radius = fallback_radius
  )
  wb_elapsed <- unname(proc.time()[["elapsed"]]) - wb_start

  delta <- abs(true_test_median - pred_test_median)
  wb_row <- data.frame(
    alpha = alpha,
    sim_id = sim_id,
    n_test = n_test,
    method = "Weighted Batch",
    root_found = NA_integer_,
    covered = as.integer(delta <= q_wb),
    width = 2 * q_wb,
    comp_time_sec = wb_elapsed
  )

  if (n_test > n_cal) {
    return(wb_row)
  }

  basic_start <- unname(proc.time()[["elapsed"]])
  basic_res <- basic_cutoff(
    y_cal = y_cal,
    mu_cal = mu_cal,
    pi_cal = pi_cal,
    m = n_test,
    alpha = alpha,
    pi_bar = pi_bar,
    fallback_radius = fallback_radius,
    comb_idx = comb_cache[[as.character(n_test)]]
  )
  basic_elapsed <- unname(proc.time()[["elapsed"]]) - basic_start
  q_basic <- basic_res$q

  basic_row <- data.frame(
    alpha = alpha,
    sim_id = sim_id,
    n_test = n_test,
    method = "Basic",
    root_found = as.integer(basic_res$root_found),
    covered = as.integer(delta <= q_basic),
    width = 2 * q_basic,
    comp_time_sec = basic_elapsed
  )

  bind_rows(basic_row, wb_row)
}

# ---------------------------------------------------------------------
# Precompute combinations once for valid Basic n_test values (<= n_cal)
# ---------------------------------------------------------------------
valid_basic_m <- n_test_grid[n_test_grid <= n_cal]
comb_cache <- lapply(
  as.character(valid_basic_m),
  function(m) combn(n_cal, as.integer(m), simplify = TRUE)
)
names(comb_cache) <- as.character(valid_basic_m)

# ---------------------------------------------------------------------
# Parallel simulation
# ---------------------------------------------------------------------
jobs <- expand.grid(
  alpha = alpha_grid,
  n_test = n_test_grid,
  sim_id = seq_len(N_SIM),
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)

detected_cores <- suppressWarnings(detectCores(logical = TRUE))
if (is.na(detected_cores) || detected_cores < 1L) {
  detected_cores <- 1L
}
n_cores <- max(1L, detected_cores - 1L)

message("Using ", n_cores, " cores.")
message("Total runs: ", nrow(jobs), " (", N_SIM, " per alpha x n_test).")

results_list <- mclapply(
  seq_len(nrow(jobs)),
  function(i) {
    run_one_experiment(
      alpha = jobs$alpha[i],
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
results$alpha <- factor(results$alpha, levels = alpha_grid)

# Width adjustment rule requested by user for Basic method:
# - If no root is found in an (alpha, n_test) group, set mean width to 8.
# - If roots are found in some simulations, average width only over root-found simulations.
results <- results %>%
  mutate(alpha_num = as.numeric(as.character(alpha)),
         n_test_num = as.integer(as.character(n_test)))

basic_root_totals <- results %>%
  filter(method == "Basic") %>%
  group_by(alpha_num, n_test_num) %>%
  summarise(root_found_total = sum(root_found, na.rm = TRUE), .groups = "drop")

results <- results %>%
  left_join(basic_root_totals, by = c("alpha_num", "n_test_num")) %>%
  mutate(
    width_for_plot = case_when(
      method == "Weighted Batch" ~ width,
      method == "Basic" & root_found_total == 0 ~ 8,
      method == "Basic" & root_found == 1 ~ width,
      method == "Basic" & root_found == 0 ~ NA_real_,
      TRUE ~ width
    )
  ) %>%
  select(-alpha_num, -n_test_num, -root_found_total)

plot_df <- results %>%
  group_by(alpha, n_test, method) %>%
  arrange(sim_id, .by_group = TRUE) %>%
  mutate(block = floor((row_number() - 1) / block_size) + 1) %>%
  group_by(alpha, n_test, method, block) %>%
  summarise(
    mean_coverage = mean(covered),
    mean_width = mean(width_for_plot, na.rm = TRUE),
    mean_comp_time = mean(comp_time_sec, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    mean_width = ifelse(is.nan(mean_width), NA_real_, mean_width),
    mean_comp_time = ifelse(is.nan(mean_comp_time), NA_real_, mean_comp_time)
  )

summary_table <- results %>%
  group_by(alpha, n_test, method) %>%
  summarise(
    coverage = mean(covered),
    mean_width = mean(width_for_plot, na.rm = TRUE),
    sd_width = sd(width_for_plot, na.rm = TRUE),
    mean_comp_time = mean(comp_time_sec, na.rm = TRUE),
    sd_comp_time = sd(comp_time_sec, na.rm = TRUE),
    .groups = "drop"
  )

basic_root_summary <- results %>%
  filter(method == "Basic") %>%
  group_by(alpha, n_test) %>%
  summarise(
    root_found_count = sum(root_found, na.rm = TRUE),
    root_not_found_count = sum(1L - root_found, na.rm = TRUE),
    root_found_rate = mean(root_found, na.rm = TRUE),
    .groups = "drop"
  )

make_plots_for_alpha <- function(alpha_value) {
  pdat <- plot_df %>% filter(as.numeric(as.character(alpha)) == alpha_value)
  tdat <- summary_table %>%
    filter(as.numeric(as.character(alpha)) == alpha_value) %>%
    mutate(n_test_num = as.integer(as.character(n_test)))

  p_coverage <- ggplot(
    pdat,
    aes(x = n_test, y = .data$mean_coverage, fill = method)
  ) +
    geom_boxplot(
      position = position_dodge2(width = 0.75, preserve = "single"),
      width = 0.6,
      outlier.alpha = 0.4
    ) +
    geom_hline(yintercept = 1 - alpha_value, linetype = "dashed") +
    coord_cartesian(ylim = c(0, 1)) +
    labs(
      x = expression(n[test]),
      y = "Mean coverage",
      fill = "Prediction set"
    ) +
    theme_bw(base_size = 13) +
    theme(
      legend.position = "bottom",
      axis.title = element_text(size = 15, face = "bold"),
      legend.title = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 13, face = "bold")
    )

  p_width <- ggplot(
    pdat,
    aes(x = n_test, y = .data$mean_width, fill = method)
  ) +
    geom_boxplot(
      position = position_dodge2(width = 0.75, preserve = "single"),
      width = 0.6,
      outlier.alpha = 0.4
    ) +
    labs(
      x = expression(n[test]),
      y = "Mean width",
      fill = "Prediction set"
    ) +
    theme_bw(base_size = 13) +
    theme(
      legend.position = "bottom",
      axis.title = element_text(size = 15, face = "bold"),
      legend.title = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 13, face = "bold")
    )

  p_time <- ggplot(
    tdat,
    aes(x = .data$n_test_num, y = .data$mean_comp_time, color = method, group = method)
  ) +
    geom_line(linewidth = 1.1) +
    geom_point(size = 2.2) +
    scale_x_continuous(breaks = n_test_grid) +
    labs(
      x = expression(n[test]),
      y = "Computational time (seconds)",
      color = "Prediction set"
    ) +
    theme_bw(base_size = 13) +
    theme(
      legend.position = "bottom",
      axis.title = element_text(size = 15, face = "bold"),
      legend.title = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 13, face = "bold")
    )

  list(coverage = p_coverage, width = p_width, time = p_time)
}

plots_alpha_01 <- make_plots_for_alpha(0.1)
plots_alpha_03 <- make_plots_for_alpha(0.3)

ggsave(
  filename = file.path(output_dir, "median_coverage_boxplot_basic_weighted_alpha_0p1_ntest_1_2_5_15_30.pdf"),
  plot = plots_alpha_01$coverage,
  width = 8,
  height = 5.5
)
ggsave(
  filename = file.path(output_dir, "median_width_boxplot_basic_weighted_alpha_0p1_ntest_1_2_5_15_30.pdf"),
  plot = plots_alpha_01$width,
  width = 8,
  height = 5.5
)
ggsave(
  filename = file.path(output_dir, "median_coverage_boxplot_basic_weighted_alpha_0p3_ntest_1_2_5_15_30.pdf"),
  plot = plots_alpha_03$coverage,
  width = 8,
  height = 5.5
)
ggsave(
  filename = file.path(output_dir, "median_width_boxplot_basic_weighted_alpha_0p3_ntest_1_2_5_15_30.pdf"),
  plot = plots_alpha_03$width,
  width = 8,
  height = 5.5
)
ggsave(
  filename = file.path(output_dir, "median_computational_time_lineplot_basic_weighted_alpha_0p1_ntest_1_2_5_15_30.pdf"),
  plot = plots_alpha_01$time,
  width = 8,
  height = 5.5
)
ggsave(
  filename = file.path(output_dir, "median_computational_time_lineplot_basic_weighted_alpha_0p3_ntest_1_2_5_15_30.pdf"),
  plot = plots_alpha_03$time,
  width = 8,
  height = 5.5
)

saveRDS(results, file.path(output_dir, "median_cache_method_comparison_alpha_sweep_results.rds"))
saveRDS(plot_df, file.path(output_dir, "median_cache_method_comparison_alpha_sweep_plot_data.rds"))
saveRDS(summary_table, file.path(output_dir, "median_cache_method_comparison_alpha_sweep_summary.rds"))
saveRDS(basic_root_summary, file.path(output_dir, "median_cache_method_comparison_alpha_sweep_basic_root_counts.rds"))

write.csv(results, file.path(output_dir, "median_cache_method_comparison_alpha_sweep_results.csv"), row.names = FALSE)
write.csv(plot_df, file.path(output_dir, "median_cache_method_comparison_alpha_sweep_plot_data.csv"), row.names = FALSE)
write.csv(summary_table, file.path(output_dir, "median_cache_method_comparison_alpha_sweep_summary.csv"), row.names = FALSE)
write.csv(basic_root_summary, file.path(output_dir, "median_cache_method_comparison_alpha_sweep_basic_root_counts.csv"), row.names = FALSE)

message("Saved new median plots and cache in ", output_dir)
print(summary_table)
