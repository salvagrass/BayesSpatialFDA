library(ggplot2)
library(Matrix)
devtools::load_all()

set.seed(42)

res <- readRDS("results/gibbs_fit.rds")

fit      <- res$fit
mesh     <- res$mesh
matrices <- res$spde_matrices
years    <- res$years

V          <- mesh$n
C_vec      <- rowSums(matrices$C)
weight_vec <- C_vec / sum(C_vec)

target_year    <- 2017L
centered_years <- years - mean(years)
delta_years    <- target_year - mean(years)
t_ss           <- sum(centered_years^2)

## Extracting thinned SPDE hyperparameters aligned with saved betas
theta_draws <- do.call(c, lapply(fit, function(chain) {
num_saved_betas <- length(chain$beta)
idx_to_save <- round(seq(1, length(chain$theta), length.out = num_saved_betas))
chain$theta[idx_to_save]
}))

## Extracting all thinned betas
beta_draws <- do.call(c, lapply(fit, function(chain) chain$beta))

max_samples    <- 500L
samples_to_use <- min(max_samples, length(theta_draws))
idx_to_use     <- round(seq(1, length(theta_draws), length.out = samples_to_use))

# Output matrices: V x samples_to_use (rows = vertices, cols = simulations)
fut_anom_mat <- matrix(0, nrow = V, ncol = samples_to_use)
fut_temp_mat <- matrix(0, nrow = V, ncol = samples_to_use)
u_sd_check   <- numeric(samples_to_use)

for (s in seq_len(samples_to_use)) {
  k          <- idx_to_use[s]
  curr_theta <- theta_draws[[k]]
  curr_beta  <- beta_draws[[k]]

  baseline_mean  <- rowMeans(curr_beta)
  warming_degree <- as.numeric(curr_beta %*% centered_years) / t_ss


  Q_k <- build_precision_matrix(
    spde_matrices = matrices,
    kappa         = curr_theta[1],
    sigma_beta    = curr_theta[2],
    v1            = curr_theta[3],
    v2            = curr_theta[4]
  )

  Q_k    <- forceSymmetric(Q_k)
  chol_Q <- Cholesky(Q_k, LDL = FALSE, perm = TRUE)

  z   <- rnorm(V)
  y   <- solve(chol_Q, z, system = "Lt")
  u_k <- as.numeric(solve(chol_Q, y, system = "Pt"))

  u_sd_check[s] <- sd(u_k)

  future_anomaly     <- delta_years * warming_degree + u_k
  fut_anom_mat[, s]  <- future_anomaly
  fut_temp_mat[, s]  <- future_anomaly + baseline_mean
}

cat(sprintf("Sanity check SD(u_k): mean = %.3f deg C\n", mean(u_sd_check)))

global_fut_anom <- as.numeric(crossprod(weight_vec, fut_anom_mat))
cat(sprintf(
  "Projected global anomaly in %d (vs 1983-2007): %+.2f deg C [95%% PI: %+.2f, %+.2f] | P(>0) = %.3f\n",
  target_year,
  mean(global_fut_anom),
  quantile(global_fut_anom, 0.025),
  quantile(global_fut_anom, 0.975),
  mean(global_fut_anom > 0)
))

## A possible future realization)
p_realization <- plot_spde_field_sphere(
  mesh = mesh,
  field_vector = fut_anom_mat[, 1],
  main_title = sprintf("Simulated Anomaly Realization in %d (vs. 1983-2007)", target_year),
  palette = "RdBu",
  rev_palette = TRUE,
  zlim = c(-3, 3),
  legend_title = expression(Delta * degree * "C")
)


## Probability of exceeding +1 °C
prob_gt_1C <- rowMeans(fut_anom_mat > 1.0)
p_exceed <- plot_spde_field_sphere(
  mesh = mesh,
  field_vector = prob_gt_1C,
  main_title = bquote("Predictive Probability P(" * Delta * T[.(target_year)](s) > 1 * degree * "C | Y)"),
  palette = c("#f7f7f7", "#fee8c8", "#fdbb84", "#e34a33", "#990000"),
  rev_palette = FALSE,
  zlim = c(0, 1),
  legend_title = "Prob.",
  coast_color = "grey25",
  coast_lwd = 0.35
)

print(p_realization)
print(p_pred_sd)
print(p_exceed)