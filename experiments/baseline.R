# ==============================================================================
# PROGETTO BAYESIANO: INVERSE-WISHART BASELINE
# Model:
#   Y_i = Phi %*% beta_i + eps_i,      eps_i  ~ N_N(0, sigma2_e * I_N)
#   beta_i | mu, Sigma                 ~ N_V(mu, Sigma)
#   mu                                 ~ N_V(mu0, Q0^-1)
#   Sigma                              ~ IW(nu_prior, Psi_prior)
#   sigma2_e                           ~ Inv-Gamma(a_eps, b_eps)
# ==============================================================================

library(fmesher)
library(Matrix)
library(devtools)

devtools::load_all()

# Helper: campiona da N_V(Q^-1 rhs, Q^-1) via Cholesky della precisione Q
# Supporta sia un singolo vettore rhs (V) sia una matrice rhs (V x M)
rmvnorm_prec <- function(Q, rhs) {
  Q_sym <- 0.5 * (Q + t(Q))
  R <- chol(Q_sym) # R^T R = Q_sym
  rhs_m <- as.matrix(rhs)
  k <- ncol(rhs_m)
  y <- backsolve(R, rhs_m, transpose = TRUE)
  z <- matrix(stats::rnorm(nrow(Q_sym) * k), nrow = nrow(Q_sym), ncol = k)
  out <- backsolve(R, y + z)
  if (is.null(dim(rhs))) as.numeric(out) else out
}

# ==============================================================================
# Statistical Validation (5x5 mesh, 25 years)
# ==============================================================================
cat("\n--- PART 1: STATISTICAL VALIDATION| 5x5 MESH ---\n")

set.seed(123)
n_side <- 5L
locs_25 <- as.matrix(expand.grid(
  x = seq(0, 5, length.out = n_side),
  y = seq(0, 5, length.out = n_side)
))

# Triangolazione pura sui 25 nodi (evita i 16 vertici esterni non osservati)
toy_mesh_sq <- if (exists("fm_delaunay_2d", envir = asNamespace("fmesher"))) {
  fmesher::fm_delaunay_2d(locs_25)
} else {
  fmesher::fm_rcdt_2d_inla(loc = locs_25, extend = FALSE)
}
nv <- toy_mesh_sq$n

loc_obs <- as.matrix(expand.grid(
  x = seq(0, 5, length.out = 10L),
  y = seq(0, 5, length.out = 10L)
))

# Toy Data Generation
M_years <- 25L
toy_data <- generate_toy_data(
  mesh = toy_mesh_sq,
  num_year = M_years,
  mu_prior_mean = 15.0,
  Q_mu = 1.0,
  kappa = 1.0,
  sigma_beta = 1.0,
  v1 = 0.0,
  v2 = 0.0,
  sigma_e = 0.1,
  locs = loc_obs,
  seed = 42
)

Y_mat <- as.matrix(toy_data$y_mat) # N x M
Phi <- as(toy_data$Phi, "dgCMatrix") # N x V
N_obs <- nrow(Y_mat)
M <- ncol(Y_mat)
mu_real <- as.numeric(toy_data$mu_true) # V
beta_real_mat <- as.matrix(toy_data$beta_mat) # V x M
truth <- toy_data$params


# True spde variance
spde_mats_true <- build_spde_matrices(toy_mesh_sq, manifold = "planar")
Q_beta_true <- build_precision_matrix(
  spde_matrices = spde_mats_true,
  kappa = truth$kappa,
  sigma_beta = truth$sigma_beta,
  v1 = truth$v1,
  v2 = truth$v2
)
Sigma_true <- as.matrix(Matrix::solve(Q_beta_true))

cat(sprintf(
  "Generated Data -> N: %d | V: %d | M: %d | Sigma_true[1,1]: %.3f\n",
  N_obs,
  nv,
  M,
  Sigma_true[1L, 1L]
))

# Precomputing quantities for Gibbs sampler
PtP <- as.matrix(Matrix::crossprod(Phi))
PtY <- as.matrix(Matrix::crossprod(Phi, Y_mat))

#  Setting up priors
mu0_prior <- rep(15.0, nv)
Q0_prior <- diag(1 / 100.0, nv)
nu_prior <- nv + 2
Psi_prior <- diag(1.0, nv)
a_eps_prior <- 1.0
b_eps_prior <- 0.1

# Setup MCMC
n_iter <- 5000L
burn_in <- 500L

samples_mu <- matrix(0, nrow = n_iter, ncol = nv)
samples_beta_1_1 <- numeric(n_iter)
samples_anom_1_1 <- numeric(n_iter)
samples_sigma2_e <- numeric(n_iter)
samples_Sigma_1_1 <- numeric(n_iter)

# Init States
y_bar <- mean(Y_mat)
current_mu <- rep(y_bar, nv)
current_beta <- matrix(y_bar, nrow = nv, ncol = M)
current_Sigma_inv <- diag(1.0, nv)
current_sigma2_e <- 0.5^2

nu_post <- nu_prior + M
a_eps_post <- a_eps_prior + 0.5 * N_obs * M

# Gibbs Sampler
start_time <- Sys.time()
for (iter in seq_len(n_iter)) {
  # 1) Step for Beta
  inv_s2 <- 1.0 / current_sigma2_e
  Q_beta_post <- inv_s2 * PtP + current_Sigma_inv
  prior_rhs_beta <- as.numeric(current_Sigma_inv %*% current_mu)
  rhs_beta <- sweep(inv_s2 * PtY, 1L, prior_rhs_beta, "+")
  current_beta <- rmvnorm_prec(Q_beta_post, rhs_beta)

  # 2) Step for mu
  Q_mu_post <- Q0_prior + M * current_Sigma_inv
  rhs_mu <- as.numeric(
    Q0_prior %*% mu0_prior + current_Sigma_inv %*% rowSums(current_beta)
  )
  current_mu <- rmvnorm_prec(Q_mu_post, rhs_mu)

  # 3) Step for Sigma
  E_mat <- sweep(current_beta, 1L, current_mu, "-") # V x M: beta_i - mu
  S_post <- Psi_prior + tcrossprod(E_mat)
  S_post <- 0.5 * (S_post + t(S_post))
  S_post_inv <- solve(S_post)
  S_post_inv <- 0.5 * (S_post_inv + t(S_post_inv))
  current_Sigma_inv <- stats::rWishart(1L, df = nu_post, Sigma = S_post_inv)[,,
    1L
  ]
  current_Sigma <- solve(current_Sigma_inv)

  # 4) Step for sigma2_e
  res_mat <- Y_mat - as.matrix(Phi %*% current_beta)
  b_eps_post <- b_eps_prior + 0.5 * sum(res_mat^2)
  current_sigma2_e <- 1.0 /
    stats::rgamma(1L, shape = a_eps_post, rate = b_eps_post)

  # Saving samples
  samples_mu[iter, ] <- current_mu
  samples_beta_1_1[iter] <- current_beta[1L, 1L]
  samples_anom_1_1[iter] <- current_beta[1L, 1L] - current_mu[1L]
  samples_sigma2_e[iter] <- current_sigma2_e
  samples_Sigma_1_1[iter] <- current_Sigma[1L, 1L]

  if (iter %% 1000L == 0L) cat("Iteration:", iter, "/", n_iter, "\n")
}
cat(
  "Elapsed time:",
  round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 2),
  "seconds\n"
)

# --- Summary (POST BURN-IN) ---
post_idx <- (burn_in + 1L):n_iter
mu_post_mean <- colMeans(samples_mu[post_idx, , drop = FALSE])

cat(sprintf(
  "RMSE mu: %.4f | estimated sigma_eps : %.4f (true: %.4f) | Sigma[1,1]: %.3f (true: %.3f)\n",
  sqrt(mean((mu_post_mean - mu_real)^2)),
  mean(sqrt(samples_sigma2_e[post_idx])),
  truth$sigma_e,
  mean(samples_Sigma_1_1[post_idx]),
  Sigma_true[1L, 1L]
))

par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1))

plot_limits <- range(c(mu_real, mu_post_mean))
plot(
  mu_real,
  mu_post_mean,
  pch = 16,
  col = "royalblue",
  xlab = "True mu",
  ylab = "Posterior Estimate",
  main = "Mean Field (Plotted vs True | Mesh 5x5)",
  xlim = plot_limits,
  ylim = plot_limits
)
abline(0, 1, col = "red", lwd = 2, lty = 2)

rmse_chain <- sapply(post_idx, function(k) {
  sqrt(mean((samples_mu[k, ] - mu_real)^2))
})
plot(
  post_idx,
  rmse_chain,
  type = "l",
  col = "darkgreen",
  xlab = "Iteration",
  ylab = "Global RMSE of mu",
  main = "Global RMSE on mu"
)

plot(
  post_idx,
  sqrt(samples_sigma2_e[post_idx]),
  type = "l",
  col = "steelblue",
  xlab = "Iteration",
  ylab = expression(sigma[epsilon]),
  main = expression("Traceplot " * sigma[epsilon])
)
abline(h = truth$sigma_e, col = "red", lwd = 2, lty = 2)

plot(
  post_idx,
  samples_Sigma_1_1[post_idx],
  type = "l",
  col = "darkorange",
  xlab = "Iteration",
  ylab = "Variance Sigma[1,1]",
  main = "Traceplot Sigma[1,1]"
)
abline(h = Sigma_true[1L, 1L], col = "red", lwd = 2, lty = 2)

plot(
  post_idx,
  samples_beta_1_1[post_idx],
  type = "l",
  col = "purple",
  xlab = "Iteration",
  ylab = "beta[1,1]",
  main = "Traceplot beta[1,1]"
)
abline(h = beta_real_mat[1L, 1L], col = "red", lwd = 2, lty = 2)

plot(
  post_idx,
  samples_anom_1_1[post_idx],
  type = "l",
  col = "firebrick",
  xlab = "Iteration",
  ylab = "beta[1,1] - mu[1]",
  main = "Anomaly: beta[1,1] - mu[1]"
)
abline(h = beta_real_mat[1L, 1L] - mu_real[1L], col = "blue", lwd = 2, lty = 2)

par(mfrow = c(1, 1))

# ==============================================================================
# Computational Stress Test (Regular Grids)
# ==============================================================================
cat("\n--- PART 2: COMPUTATIONAL STRESS TEST (REGULAR GRIDS) ---\n")

grid_sides <- c(4, 16, 32, 64, 100)
mesh_sizes <- grid_sides^2
inversion_times <- numeric(length(mesh_sizes))
n_rep <- 5L

for (i in seq_along(mesh_sizes)) {
  V_sz <- mesh_sizes[i]
  times_rep <- numeric(n_rep)

  for (r in seq_len(n_rep)) {
    dummy_mat <- crossprod(matrix(stats::rnorm(V_sz * V_sz), V_sz, V_sz)) +
      diag(0.1, V_sz)

    t_start <- proc.time()[["elapsed"]]
    dummy_inv <- solve(dummy_mat)
    t_end <- proc.time()[["elapsed"]]

    times_rep[r] <- as.numeric(t_end - t_start)
  }

  inversion_times[i] <- stats::median(times_rep)
  cat(
    "Grid Size:",
    grid_sides[i],
    "x",
    grid_sides[i],
    "(Vertices:",
    V_sz,
    ") - Median Time:",
    round(inversion_times[i], 4),
    "seconds\n"
  )
}

V_last <- mesh_sizes[length(mesh_sizes)]
T_last <- inversion_times[length(mesh_sizes)]
c_2 <- T_last / (V_last^2)
c_3 <- T_last / (V_last^3)


v_grid <- exp(seq(log(min(mesh_sizes)), log(max(mesh_sizes)), length.out = 200))
y_o2 <- c_2 * v_grid^2
y_o3 <- c_3 * v_grid^3


emp_times_pos <- pmax(inversion_times, 1e-6)
y_range <- range(c(emp_times_pos, y_o2, y_o3))

plot(
  mesh_sizes,
  emp_times_pos,
  log = "xy",
  type = "b",
  pch = 16,
  col = "darkred",
  lwd = 2,
  ylim = y_range,
  main = "Computational Explosion on Regular Grids (Log-Log)",
  xlab = "Number of Vertices of the Mesh (V)",
  ylab = "Median Inversion Time (sec)"
)

grid(equilogs = FALSE, col = "gray85")

lines(v_grid, y_o2, col = "forestgreen", lty = 2, lwd = 2)
lines(v_grid, y_o3, col = "blue", lty = 2, lwd = 2)

legend(
  "topleft",
  legend = c(
    "Empirical Time (Median)",
    expression("Theoretical Growth " * O(V^2)),
    expression("Theoretical Growth " * O(V^3))
  ),
  col = c("darkred", "forestgreen", "blue"),
  lwd = 2,
  lty = c(1, 2, 2),
  pch = c(16, NA, NA),
  seg.len = 2,
  x.intersp = 0.8,
  bty = "n"
)
