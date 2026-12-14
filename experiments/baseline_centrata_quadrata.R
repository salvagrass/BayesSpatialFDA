# ==============================================================================
# PROGETTO BAYESIANO: BASELINE INVERSE-WISHART (SENZA INTERCETTA)
# Modello:
#   Y_i = Phi %*% beta_i + eps_i,      eps_i  ~ N_N(0, sigma2_e * I_N)
#   beta_i | mu, Sigma                 ~ N_V(mu, Sigma)
#   mu                                 ~ N_V(mu0, Q0^-1)
#   Sigma                              ~ IW(nu_prior, Psi_prior)
#   sigma2_e                           ~ Inv-Gamma(a_eps, b_eps)
# ==============================================================================

library(fmesher)
library(Matrix)
library(devtools)

# --- 1. CARICAMENTO PACKAGE ---
devtools::load_all()

# Helper: campiona da N_V(Q^-1 rhs, Q^-1) via Cholesky della precisione Q
# Supporta sia un singolo vettore rhs (V) sia una matrice rhs (V x M)
rmvnorm_prec <- function(Q, rhs) {
  Q_sym <- 0.5 * (Q + t(Q))
  R     <- chol(Q_sym) # R^T R = Q_sym
  rhs_m <- as.matrix(rhs)
  k     <- ncol(rhs_m)
  y     <- backsolve(R, rhs_m, transpose = TRUE)
  z     <- matrix(stats::rnorm(nrow(Q_sym) * k), nrow = nrow(Q_sym), ncol = k)
  out   <- backsolve(R, y + z)
  if (is.null(dim(rhs))) as.numeric(out) else out
}

# ==============================================================================
# PARTE 1: VALIDAZIONE STATISTICA SU MESH 5x5 (V = 25 VERTICI, ZERO BUFFER)
# ==============================================================================
cat("\n--- PARTE 1: ESECUZIONE GIBBS SAMPLER (IW, SENZA INTERCETTA) SU MESH 5x5 ---\n")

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

# Osservazioni spaziali N != V sul dominio [0, 5]^2 (coerente con Y_i = Phi * beta_i + eps_i)
loc_obs <- as.matrix(expand.grid(
  x = seq(0, 5, length.out = 10L),
  y = seq(0, 5, length.out = 10L)
))

# Generazione Toy Dataset (M = 25 anni) con R/toy_generators.R
M_years <- 25L
toy_data <- generate_toy_data(
  mesh          = toy_mesh_sq,
  num_year      = M_years,
  mu_prior_mean = 15.0,
  Q_mu          = 1.0,
  kappa         = 1.0,
  sigma_beta    = 1.0,
  v1            = 0.0,
  v2            = 0.0,
  sigma_e       = 0.1,
  locs          = loc_obs,
  seed          = 42
)

Y_mat         <- as.matrix(toy_data$y_mat)     # N x M
Phi           <- as(toy_data$Phi, "dgCMatrix") # N x V
N_obs         <- nrow(Y_mat)
M             <- ncol(Y_mat)
mu_real       <- as.numeric(toy_data$mu_true)  # V
beta_real_mat <- as.matrix(toy_data$beta_mat)  # V x M
truth         <- toy_data$params

# Verifica assenza di nodi di buffer non osservati
stopifnot(nv == n_side^2, all(Matrix::colSums(Phi) > 0))

# Vera covarianza marginale SPDE su cui è stato simulato beta_mat (per confronto su Sigma[1,1])
spde_mats_true <- build_spde_matrices(toy_mesh_sq, manifold = "planar")
Q_beta_true <- build_precision_matrix(
  spde_matrices = spde_mats_true,
  kappa         = truth$kappa,
  sigma_beta    = truth$sigma_beta,
  v1            = truth$v1,
  v2            = truth$v2
)
Sigma_true <- as.matrix(Matrix::solve(Q_beta_true))

cat(sprintf(
  "Dati sintetici -> N oss: %d | V vertici mesh: %d | M anni: %d | Sigma_true[1,1]: %.3f\n",
  N_obs, nv, M, Sigma_true[1L, 1L]
))

# Quantità precalcolate (Phi^T Phi è V x V, densa qui perché V = 25 è piccolo)
PtP <- as.matrix(Matrix::crossprod(Phi))
PtY <- as.matrix(Matrix::crossprod(Phi, Y_mat))

# Setup prior coniugate (coerenti con le slide e con SamplerRcpp.cpp)
mu0_prior   <- rep(15.0, nv)
Q0_prior    <- diag(1 / 100.0, nv) # varianza a priori 10^2 per nodo
nu_prior    <- nv + 2              # E[Sigma] = Psi_prior / (nu_prior - V - 1) = Psi_prior
Psi_prior   <- diag(1.0, nv)
a_eps_prior <- 1.0
b_eps_prior <- 0.1

# Setup MCMC
n_iter  <- 5000L
burn_in <- 500L

samples_mu        <- matrix(0, nrow = n_iter, ncol = nv)
samples_beta_1_1  <- numeric(n_iter)
samples_anom_1_1  <- numeric(n_iter)
samples_sigma2_e  <- numeric(n_iter)
samples_Sigma_1_1 <- numeric(n_iter)

# Inizializzazione
y_bar             <- mean(Y_mat)
current_mu        <- rep(y_bar, nv)
current_beta      <- matrix(y_bar, nrow = nv, ncol = M)
current_Sigma_inv <- diag(1.0, nv)
current_sigma2_e  <- 0.5^2

nu_post    <- nu_prior + M
a_eps_post <- a_eps_prior + 0.5 * N_obs * M

# Esecuzione Gibbs Sampler
start_time <- Sys.time()
for (iter in seq_len(n_iter)) {

  # 1) Full conditional di beta_1, ..., beta_M | Y, mu, Sigma^-1, sigma2_e
  #    Precisione: (1/sigma2_e) * Phi^T Phi + Sigma^-1
  #    RHS_i:      (1/sigma2_e) * Phi^T Y_i + Sigma^-1 mu
  inv_s2         <- 1.0 / current_sigma2_e
  Q_beta_post    <- inv_s2 * PtP + current_Sigma_inv
  prior_rhs_beta <- as.numeric(current_Sigma_inv %*% current_mu)
  rhs_beta       <- sweep(inv_s2 * PtY, 1L, prior_rhs_beta, "+")
  current_beta   <- rmvnorm_prec(Q_beta_post, rhs_beta)

  # 2) Full conditional di mu | beta_1, ..., beta_M, Sigma^-1
  #    Condizionatamente a beta, mu non dipende da Y: Sigma^-1 è la precisione corretta.
  #    Precisione: Q0 + M * Sigma^-1
  #    RHS:        Q0 * mu0 + Sigma^-1 * sum_i beta_i
  Q_mu_post  <- Q0_prior + M * current_Sigma_inv
  rhs_mu     <- as.numeric(Q0_prior %*% mu0_prior + current_Sigma_inv %*% rowSums(current_beta))
  current_mu <- rmvnorm_prec(Q_mu_post, rhs_mu)

  # 3) Full conditional di Sigma | beta, mu ~ IW(nu_prior + M, S_post)
  #    Equivalente a Sigma^-1 | beta, mu ~ Wishart(df = nu_post, Sigma = S_post^-1)
  #    campionato con stats::rWishart (zero dipendenza da MCMCpack)
  E_mat             <- sweep(current_beta, 1L, current_mu, "-") # V x M: beta_i - mu
  S_post            <- Psi_prior + tcrossprod(E_mat)
  S_post            <- 0.5 * (S_post + t(S_post))
  S_post_inv        <- solve(S_post)
  S_post_inv        <- 0.5 * (S_post_inv + t(S_post_inv))
  current_Sigma_inv <- stats::rWishart(1L, df = nu_post, Sigma = S_post_inv)[, , 1L]
  current_Sigma     <- solve(current_Sigma_inv)

  # 4) Full conditional di sigma2_e | Y, beta ~ Inv-Gamma(a_eps_post, b_eps_post)
  res_mat          <- Y_mat - as.matrix(Phi %*% current_beta)
  b_eps_post       <- b_eps_prior + 0.5 * sum(res_mat^2)
  current_sigma2_e <- 1.0 / stats::rgamma(1L, shape = a_eps_post, rate = b_eps_post)

  # Salvataggio
  samples_mu[iter, ]      <- current_mu
  samples_beta_1_1[iter]  <- current_beta[1L, 1L]
  samples_anom_1_1[iter]  <- current_beta[1L, 1L] - current_mu[1L]
  samples_sigma2_e[iter]  <- current_sigma2_e
  samples_Sigma_1_1[iter] <- current_Sigma[1L, 1L]

  if (iter %% 1000L == 0L) cat("Iterazione:", iter, "/", n_iter, "\n")
}
cat("Tempo Gibbs Sampler:", round(as.numeric(difftime(Sys.time(), start_time, units = "secs")), 2), "secondi\n")

# --- RIEPILOGO E PLOT DIAGNOSTICI (POST BURN-IN) ---
post_idx     <- (burn_in + 1L):n_iter
mu_post_mean <- colMeans(samples_mu[post_idx, , drop = FALSE])

cat(sprintf(
  "RMSE campo medio mu: %.4f | sigma_eps stimata: %.4f (vera: %.4f) | Sigma[1,1]: %.3f (vera: %.3f)\n",
  sqrt(mean((mu_post_mean - mu_real)^2)),
  mean(sqrt(samples_sigma2_e[post_idx])),
  truth$sigma_e,
  mean(samples_Sigma_1_1[post_idx]),
  Sigma_true[1L, 1L]
))

par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1))

plot_limits <- range(c(mu_real, mu_post_mean))
plot(mu_real, mu_post_mean, pch = 16, col = "royalblue",
     xlab = "Vero mu", ylab = "Stima a posteriori",
     main = "Recupero mu (Mesh 5x5)", xlim = plot_limits, ylim = plot_limits)
abline(0, 1, col = "red", lwd = 2, lty = 2)

rmse_chain <- sapply(post_idx, function(k) sqrt(mean((samples_mu[k, ] - mu_real)^2)))
plot(post_idx, rmse_chain, type = "l", col = "darkgreen",
     xlab = "Iterazione", ylab = "RMSE Globale di mu", main = "RMSE Globale su mu")

plot(post_idx, sqrt(samples_sigma2_e[post_idx]), type = "l", col = "steelblue",
     xlab = "Iterazione", ylab = expression(sigma[epsilon]), main = expression("Traceplot " * sigma[epsilon]))
abline(h = truth$sigma_e, col = "red", lwd = 2, lty = 2)

plot(post_idx, samples_Sigma_1_1[post_idx], type = "l", col = "darkorange",
     xlab = "Iterazione", ylab = "Varianza Sigma[1,1]", main = "Traceplot Sigma[1,1]")
abline(h = Sigma_true[1L, 1L], col = "red", lwd = 2, lty = 2)

plot(post_idx, samples_beta_1_1[post_idx], type = "l", col = "purple",
     xlab = "Iterazione", ylab = "beta[1,1]", main = "Traceplot beta[1,1]")
abline(h = beta_real_mat[1L, 1L], col = "red", lwd = 2, lty = 2)

plot(post_idx, samples_anom_1_1[post_idx], type = "l", col = "firebrick",
     xlab = "Iterazione", ylab = "beta[1,1] - mu[1]", main = "Anomalia beta[1,1] - mu[1]")
abline(h = beta_real_mat[1L, 1L] - mu_real[1L], col = "blue", lwd = 2, lty = 2)

par(mfrow = c(1, 1))

# ==============================================================================
# PARTE 2: ESPLOSIONE COMPUTAZIONALE SU GRIGLIE REGOLARI (O(V^3))
# ==============================================================================
cat("\n--- PARTE 2: STRESS TEST COMPUTAZIONALE (GRIGLIE REGOLARI) ---\n")

grid_sides <- c(5, 10, 20, 30, 40, 50)
mesh_sizes <- grid_sides^2
inversion_times <- numeric(length(mesh_sizes))
n_rep <- 5L

for (i in seq_along(mesh_sizes)) {
  V_sz <- mesh_sizes[i]
  times_rep <- numeric(n_rep)

  for (r in seq_len(n_rep)) {
    dummy_mat <- crossprod(matrix(stats::rnorm(V_sz * V_sz), V_sz, V_sz)) + diag(0.1, V_sz)

    t_start <- proc.time()[["elapsed"]]
    dummy_inv <- solve(dummy_mat)
    t_end <- proc.time()[["elapsed"]]

    times_rep[r] <- as.numeric(t_end - t_start)
  }

  inversion_times[i] <- stats::median(times_rep)
  cat("Griglia", grid_sides[i], "x", grid_sides[i], "(Vertici:", V_sz,
      ") - Tempo mediano:", round(inversion_times[i], 4), "sec\n")
}

# --- PLOT SCALABILITÀ ---
plot(mesh_sizes, inversion_times, type = "b", pch = 16, col = "darkred", lwd = 2,
     main = "Esplosione Computazionale su Mesh Regolari",
     xlab = "Numero di Vertici della Mesh (V)", ylab = "Tempo mediano inversione (sec)")

V_last <- mesh_sizes[length(mesh_sizes)]
T_last <- inversion_times[length(mesh_sizes)]
c_2 <- T_last / (V_last^2)
c_3 <- T_last / (V_last^3)

lines(mesh_sizes, c_2 * mesh_sizes^2, col = "forestgreen", lty = 2, lwd = 2)
lines(mesh_sizes, c_3 * mesh_sizes^3, col = "blue", lty = 2, lwd = 2)

legend("topleft",
       legend = c("Tempo empirico (Mediana)",
                  expression("Crescita Teorica " ~ O(V^2)),
                  expression("Crescita Teorica " ~ O(V^3))),
       col = c("darkred", "forestgreen", "blue"),
       lwd = 2, lty = c(1, 2, 2), pch = c(16, NA, NA), bty = "n")
