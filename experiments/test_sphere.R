devtools::load_all()
library(coda)
library(fmesher)
library(Matrix)

# 1. SETUP MESH SFERICA & OSSERVAZIONI ----------------------------------------
set.seed(42)

# globe = 8 -> V = 642 vertici (veloce come il test planare, ottimo per il primo giro)
mesh <- fm_rcdt_2d_inla(globe = 8)
V <- mesh$n
M <- 25L
N <- 10000L

# 10.000 osservazioni casuali uniformi sulla sfera unitaria (x, y, z)
Z_raw <- matrix(rnorm(N * 3), ncol = 3)
loc_obs <- Z_raw / sqrt(rowSums(Z_raw^2))

cat(
  "Nr. of vertices (V):",
  V,
  "| Years (M):",
  M,
  "| Observations (N):",
  N,
  "\n"
)

# 2. GENERAZIONE DATI SINTETICI SULLA SFERA -----------------------------------
matrices <- build_spde_matrices(mesh, manifold = "spherical")

# Parametri fisici su S^2 unitaria:
# kappa = 5.0 -> rho = sqrt(8)/5 ~ 0.56 rad (~3600 km)
# anisotropia a = exp(sqrt(0.5^2 + 0.4^2)) ~ 1.90 (es. venti/correnti Est-Ovest)
truth <- list(
  kappa = 5.0,
  sigma_beta = 1.0,
  v1 = 0.5,
  v2 = 0.4,
  sigma_e = 0.25
)

# Media climatologica realistica: gradiente equatore-poli + campo SPDE liscio
mu_lat <- 25 * (1 - mesh$loc[, 3]^2) - 15
Q_mu <- fm_matern_precision(mesh, rho = 0.8, sigma = 4.0, alpha = 2)

sim_data <- generate_toy_data(
  mesh = mesh,
  num_year = M,
  mu_prior_mean = mu_lat,
  Q_mu = Q_mu,
  kappa = truth$kappa,
  sigma_beta = truth$sigma_beta,
  v1 = truth$v1,
  v2 = truth$v2,
  sigma_e = truth$sigma_e,
  locs = loc_obs,
  seed = 123
)

Y_mat <- sim_data$y_mat
Phi <- sim_data$Phi

# 3. CHIAMATA AL GIBBS SAMPLER C++ --------------------------------------------
num_iteration <- 10000L
num_burn_in <- 2000L

Phi <- as(Phi, "dgCMatrix")
Y_mat <- as.matrix(Y_mat)
Gx <- as(matrices$K11, "dgCMatrix")
Gy <- as(matrices$K22, "dgCMatrix")
Gxy <- as(matrices$K12, "dgCMatrix")
C_vec <- as.numeric(Matrix::diag(matrices$C))

cat("\n[R] Starting C++ Gibbs Engine (Sphere)...\n")
t_start <- proc.time()

record_full <- list(
  "theta",
  "sigma2",
  list(target = "mu", thin = 100L),
  list(target = "beta", thin = 100L)
)

Q_mu_prec <- build_precision_matrix(
  spde_matrices = matrices,
  kappa = 1.5,
  sigma_beta = 30,
  v1 = 0.7,
  v2 = 0.0
)


priors <- list(
  mu = list(mean = 15, prec = Q_mu_prec),
  sigma2 = list(shape = 1, rate = 0.1),
  theta = list(
    type = "eg",
    lambda_kappa = 0.53,
    lambda_sigma = 1.20,
    prec_v = 1.13
  )
)

fit <- run_gibbs_sampler(
  Phi = Phi,
  Y = Y_mat,
  Gx = Gx,
  Gy = Gy,
  Gxy = Gxy,
  C = C_vec,
  num_iters = num_iteration,
  num_burn_in = num_burn_in,
  record = record_full,
  prior = priors,
  parallel = list(chain_threads = 3L, chol_threads = 5L),
  proposal = list(type = "haario", cov = 0.01, warmup = 1000L)
)

elapsed <- (proc.time() - t_start)[["elapsed"]]
cat(sprintf("\n[R] C++ Sampler Finished in %.2f s\n", elapsed))

# 4. ANALISI CON CODA & GROUND TRUTH ------------------------------------------
idx_check <- 200L

sigma_eps_mcmc <- mcmc.list(lapply(fit, function(ch) {
  mcmc(unlist(ch$sigma2), start = num_burn_in + 1)
}))

theta_mcmc <- mcmc.list(lapply(fit, function(ch) {
  mat <- do.call(rbind, ch$theta)
  colnames(mat) <- c("kappa", "sigma_beta", "v1", "v2")
  mcmc(mat, start = num_burn_in + 1)
}))

mu_check_mcmc <- mcmc.list(lapply(fit, function(ch) {
  mat <- do.call(rbind, ch$mu)
  mcmc(mat[, idx_check], start = num_burn_in + 1)
}))

beta_check_mcmc <- mcmc.list(lapply(fit, function(ch) {
  vec <- sapply(ch$beta, function(m) m[idx_check, 1])
  mcmc(vec, start = num_burn_in + 1)
}))

se_arr <- as.matrix(sigma_eps_mcmc)
th_arr <- as.matrix(theta_mcmc)
mu_arr <- as.matrix(mu_check_mcmc)
be_arr <- as.matrix(beta_check_mcmc)

summary_table <- data.frame(
  Parameter = c(
    "sigma2_epsilon",
    "kappa",
    "sigma_beta",
    "v1",
    "v2",
    "mu[200]",
    "beta[200,1]"
  ),
  True_Value = c(
    truth$sigma_e^2,
    truth$kappa,
    truth$sigma_beta,
    truth$v1,
    truth$v2,
    sim_data$mu_true[idx_check],
    sim_data$beta_mat[idx_check, 1]
  ),
  Mean = unname(c(mean(se_arr), colMeans(th_arr), mean(mu_arr), mean(be_arr))),
  CI_2.5 = unname(c(
    quantile(se_arr, 0.025),
    apply(th_arr, 2, quantile, probs = 0.025),
    quantile(mu_arr, 0.025),
    quantile(be_arr, 0.025)
  )),
  CI_97.5 = unname(c(
    quantile(se_arr, 0.975),
    apply(th_arr, 2, quantile, probs = 0.975),
    quantile(mu_arr, 0.975),
    quantile(be_arr, 0.975)
  ))
)
print(summary_table, row.names = FALSE, digits = 4)

# 5. ERRORE RICOSTRUZIONE SPAZIALE --------------------------------------------
mu_mean <- colMeans(do.call(
  rbind,
  lapply(fit, function(ch) do.call(rbind, ch$mu))
))
all_beta <- unlist(lapply(fit, function(x) x$beta), recursive = FALSE)
beta_year1_mean <- (Reduce("+", all_beta) / length(all_beta))[, 1]

cat(sprintf(
  "\nMU -> MAE: %.4f | RMSE: %.4f\n",
  mean(abs(mu_mean - sim_data$mu_true)),
  sqrt(mean((mu_mean - sim_data$mu_true)^2))
))
cat(sprintf(
  "BETA (Anno 1) -> MAE: %.4f | RMSE: %.4f\n",
  mean(abs(beta_year1_mean - sim_data$beta_mat[, 1])),
  sqrt(mean((beta_year1_mean - sim_data$beta_mat[, 1])^2))
))


# --- Diagnostica di convergenza (Gelman-Rubin R-hat) -------------------------
cat("\n--- Gelman-Rubin R-hat ---\n")
print(gelman.diag(sigma_eps_mcmc)$psrf)
print(gelman.diag(theta_mcmc)$psrf)

# --- Plot Iperparametri (Traceplot + Densità) --------------------------------
true_sigma2 <- truth$sigma_e^2
true_theta <- c(truth$kappa, truth$sigma_beta, truth$v1, truth$v2)
param_names <- c("kappa", "sigma_beta", "v1", "v2")

par(mfrow = c(5, 2), mar = c(2.5, 4, 2.5, 1))

traceplot(sigma_eps_mcmc, main = expression("Traccia - " * sigma[epsilon]^2))
abline(h = true_sigma2, col = "red", lwd = 2, lty = 2)
densplot(sigma_eps_mcmc, main = expression("Densità - " * sigma[epsilon]^2))
abline(v = true_sigma2, col = "red", lwd = 2, lty = 2)

for (i in 1:4) {
  traceplot(
    theta_mcmc[, i, drop = FALSE],
    main = paste("Traccia -", param_names[i])
  )
  abline(h = true_theta[i], col = "red", lwd = 2, lty = 2)
  densplot(
    theta_mcmc[, i, drop = FALSE],
    main = paste("Densità -", param_names[i])
  )
  abline(v = true_theta[i], col = "red", lwd = 2, lty = 2)
}

par(mfrow = c(1, 1))
