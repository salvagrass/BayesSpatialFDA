# ==============================================================================
# BENCHMARK ACCURATEZZA E SCALABILITÀ: SPDE ANISOTROPO (C++) vs INVERSE-WISHART
# Modello (senza intercetta):
#   Y_i = Phi %*% beta_i + eps_i,      eps_i  ~ N_N(0, sigma2_e * I_N)
#   beta_i | mu, theta                 ~ N_V(mu, Q(theta)^-1)
# ==============================================================================

# Esecuzione dalla root del progetto:
# source("experiments/benchmark_spde_cpp_vs_iw.R")

library(fmesher)
library(Matrix)
library(devtools)

# --- 1. CARICAMENTO PACKAGE ---
devtools::load_all()

# Helper: conversione sicura e sparsa a dgCMatrix (senza warning su Matrix >= 1.5)
to_dgCMatrix <- function(M) {
  as(as(M, "CsparseMatrix"), "generalMatrix")
}

# Helper: campiona da N_V(Q^-1 rhs, Q^-1) via Cholesky densa (per benchmark IW)
rmvnorm_prec_dense <- function(Q, rhs) {
  Q_sym <- 0.5 * (Q + t(Q))
  R <- chol(Q_sym)
  rhs_m <- as.matrix(rhs)
  k <- ncol(rhs_m)
  y <- backsolve(R, rhs_m, transpose = TRUE)
  z <- matrix(stats::rnorm(nrow(Q_sym) * k), nrow = nrow(Q_sym), ncol = k)
  out <- backsolve(R, y + z)
  if (is.null(dim(rhs))) as.numeric(out) else out
}

# Benchmark empirico di n_rep iterazioni Gibbs Inverse-Wishart (denso, senza MCMCpack)
benchmark_iw_ms_per_iter <- function(Y_mat, Phi, n_rep = 5L) {
  N_obs <- nrow(Y_mat)
  M <- ncol(Y_mat)
  V <- ncol(Phi)

  PtP <- as.matrix(Matrix::crossprod(Phi))
  PtY <- as.matrix(Matrix::crossprod(Phi, Y_mat))

  mu0_prior <- rep(15.0, V)
  Q0_prior <- diag(1 / 100.0, V)
  nu_post <- V + 2 + M
  Psi_prior <- diag(1.0, V)
  a_eps_post <- 1.0 + 0.5 * N_obs * M
  b_eps_prior <- 0.1

  y_bar <- mean(Y_mat)
  curr_mu <- rep(y_bar, V)
  curr_beta <- matrix(y_bar, nrow = V, ncol = M)
  curr_Sig_inv <- diag(1.0, V)
  curr_s2 <- 0.25^2

  t0 <- proc.time()[["elapsed"]]
  for (r in seq_len(n_rep)) {
    # 1) beta_1, ..., beta_M | rest
    inv_s2 <- 1.0 / curr_s2
    Q_beta <- inv_s2 * PtP + curr_Sig_inv
    rhs_beta <- sweep(
      inv_s2 * PtY,
      1L,
      as.numeric(curr_Sig_inv %*% curr_mu),
      "+"
    )
    curr_beta <- rmvnorm_prec_dense(Q_beta, rhs_beta)

    # 2) mu | beta, Sigma^-1
    Q_mu <- Q0_prior + M * curr_Sig_inv
    rhs_mu <- as.numeric(
      Q0_prior %*% mu0_prior + curr_Sig_inv %*% rowSums(curr_beta)
    )
    curr_mu <- rmvnorm_prec_dense(Q_mu, rhs_mu)

    # 3) Sigma^-1 | beta, mu ~ Wishart(nu_post, S_post^-1) via stats::rWishart
    E_mat <- sweep(curr_beta, 1L, curr_mu, "-")
    S_post <- Psi_prior + tcrossprod(E_mat)
    S_post <- 0.5 * (S_post + t(S_post))
    S_post_inv <- solve(S_post)
    S_post_inv <- 0.5 * (S_post_inv + t(S_post_inv))
    curr_Sig_inv <- stats::rWishart(1L, df = nu_post, Sigma = S_post_inv)[,, 1L]

    # 4) sigma2_e | Y, beta
    res_mat <- Y_mat - as.matrix(Phi %*% curr_beta)
    curr_s2 <- 1.0 /
      stats::rgamma(
        1L,
        shape = a_eps_post,
        rate = b_eps_prior + 0.5 * sum(res_mat^2)
      )
  }
  elapsed <- proc.time()[["elapsed"]] - t0

  1000.0 * elapsed / n_rep # ms per singola iterazione Gibbs
}

# --- 2. CONFIGURAZIONE DEL BENCHMARK ---
grid_sizes <- c(10L, 15L, 20L, 30L) # V = 100, 225, 400, 900 vertici
M_years <- 25L
n_iter <- 2000L # burn_in > 100 per adattamento Haario; 45 draw di mu su 3 catene
burn_in <- 500L

truth <- list(
  mu_prior_mean = 15.0,
  kappa = 3.0, # su [0, 1]^2: range rho = sqrt(8)/3 ~ 0.94
  sigma_beta = 1.0,
  v1 = 0.4,
  v2 = 0.3,
  sigma_e = 0.25
)

n_grids <- length(grid_sizes)
real_V_list <- integer(n_grids)
time_spde_tot <- numeric(n_grids)
ms_per_iter_spde <- numeric(n_grids)
ms_per_iter_iw <- numeric(n_grids)
summary_rows <- vector("list", n_grids)

all_mu_real <- numeric(0)
all_mu_post <- numeric(0)
all_grid_id <- integer(0)

cat(
  "========================================================================\n"
)
cat(" BENCHMARK ACCURATEZZA & SCALABILITÀ: SPDE ANISOTROPO (C++) vs IW DENSO\n")
cat(
  "========================================================================\n\n"
)

# --- 3. CICLO SUI DIVERSI NUMERI DI NODI ---
for (idx in seq_len(n_grids)) {
  gs <- grid_sizes[idx]
  cat(
    "------------------------------------------------------------------------\n"
  )
  cat(sprintf(" RUN %d/%d: GRIGLIA %dx%d\n", idx, n_grids, gs, gs))

  # A) Creazione mesh regolare su [0, 1]^2 senza nodi esterni di buffer
  x_seq <- seq(0, 1, length.out = gs)
  y_seq <- seq(0, 1, length.out = gs)
  locs_square <- as.matrix(expand.grid(x = x_seq, y = y_seq))

  mesh_current <- if (
    exists("fm_delaunay_2d", envir = asNamespace("fmesher"))
  ) {
    fmesher::fm_delaunay_2d(locs_square)
  } else {
    fmesher::fm_rcdt_2d_inla(loc = locs_square, extend = FALSE)
  }

  V <- mesh_current$n
  real_V_list[idx] <- V
  cat(sprintf(" -> Vertici della mesh (V): %d\n", V))

  # B) Assemblaggio matrici sparse SPDE anisotrope (C, K11, K12, K22)
  matrices <- build_spde_matrices(mesh_current, manifold = "planar")
  stopifnot(all(c("C", "K11", "K12", "K22") %in% names(matrices)))

  Gx <- to_dgCMatrix(matrices$K11)
  Gy <- to_dgCMatrix(matrices$K22)
  Gxy <- to_dgCMatrix(matrices$K12)
  C_vec <- as.numeric(Matrix::diag(matrices$C))

  # C) Generazione dati sintetici (nuova firma R/toy_generators.R, senza intercetta)
  sim <- generate_toy_data(
    mesh = mesh_current,
    num_year = M_years,
    mu_prior_mean = truth$mu_prior_mean,
    Q_mu = Matrix::Diagonal(V, 1.0),
    kappa = truth$kappa,
    sigma_beta = truth$sigma_beta,
    v1 = truth$v1,
    v2 = truth$v2,
    sigma_e = truth$sigma_e,
    locs = NULL,
    seed = 42L + idx
  )

  Y_mat <- as.matrix(sim$y_mat)
  Phi <- to_dgCMatrix(sim$Phi)
  mu_real <- as.numeric(sim$mu_true)

  # D) Esecuzione Gibbs Sampler SPDE Anisotropo in C++ (3 catene parallele)
  t_start <- proc.time()[["elapsed"]]

  recorder <- list(
    "theta",
    "sigma2",
    "mu",
    "beta"
  )

  fit <- run_gibbs_sampler(
    Phi = Phi,
    Y = Y_mat,
    Gx = Gx,
    Gy = Gy,
    Gxy = Gxy,
    C = C_vec,
    num_chains = 1,
    num_iters = n_iter,
    num_burn_in = burn_in,
    record = recorder
  )
  exec_time <- proc.time()[["elapsed"]] - t_start

  time_spde_tot[idx] <- exec_time
  ms_per_iter_spde[idx] <- 1000.0 * exec_time / n_iter

  # Estrazione stime a posteriori (tutte le catene post burn-in)
  mu_samples_mat <- do.call(
    rbind,
    lapply(fit, function(ch) do.call(rbind, ch$mu))
  )
  mu_post_mean <- colMeans(mu_samples_mat)

  theta_mat <- do.call(
    rbind,
    lapply(fit, function(ch) do.call(rbind, ch$theta))
  )
  colnames(theta_mat) <- c("kappa", "sigma_beta", "v1", "v2")
  sigma_e_draws <- sqrt(as.numeric(unlist(lapply(fit, `[[`, "sigma_epsilon"))))
  aniso_draws <- exp(sqrt(theta_mat[, "v1"]^2 + theta_mat[, "v2"]^2))

  rmse_mu <- sqrt(mean((mu_post_mean - mu_real)^2))

  # E) Misura empirica del tempo per iterazione della baseline Inverse-Wishart densa
  n_rep_iw <- if (V <= 225L) {
    15L
  } else if (V <= 400L) {
    8L
  } else {
    3L
  }
  ms_per_iter_iw[idx] <- benchmark_iw_ms_per_iter(Y_mat, Phi, n_rep = n_rep_iw)
  speedup <- ms_per_iter_iw[idx] / ms_per_iter_spde[idx]

  cat(sprintf(
    " -> SPDE C++ (%d iter, %d catene): %.2f s (%.3f ms/iter) | RMSE mu: %.3f\n",
    n_iter,
    length(fit),
    exec_time,
    ms_per_iter_spde[idx],
    rmse_mu
  ))
  cat(sprintf(
    " -> IW denso (media su %d iter)  : %.3f ms/iter (proj %d iter: %.1f s) | Speedup: %.1fx\n\n",
    n_rep_iw,
    ms_per_iter_iw[idx],
    n_iter,
    ms_per_iter_iw[idx] * n_iter / 1000.0,
    speedup
  ))

  all_mu_real <- c(all_mu_real, mu_real)
  all_mu_post <- c(all_mu_post, mu_post_mean)
  all_grid_id <- c(all_grid_id, rep(idx, V))

  summary_rows[[idx]] <- data.frame(
    Griglia = sprintf("%dx%d", gs, gs),
    V = V,
    RMSE_mu = round(rmse_mu, 3),
    sigma_e_hat = round(mean(sigma_e_draws), 3),
    kappa_hat = round(mean(theta_mat[, "kappa"]), 2),
    sigma_b_hat = round(mean(theta_mat[, "sigma_beta"]), 2),
    aniso_hat = round(mean(aniso_draws), 2),
    SPDE_ms_iter = round(ms_per_iter_spde[idx], 3),
    IW_ms_iter = round(ms_per_iter_iw[idx], 3),
    Speedup_x = round(speedup, 1),
    stringsAsFactors = FALSE
  )
}

# --- 4. TABELLA RIASSUNTIVA E STIMA ESPONENTI EMPIRICI ---
summary_tab <- do.call(rbind, summary_rows)
slope_spde <- unname(stats::coef(stats::lm(
  log10(ms_per_iter_spde) ~ log10(real_V_list)
))[2])
slope_iw <- unname(stats::coef(stats::lm(
  log10(ms_per_iter_iw) ~ log10(real_V_list)
))[2])

cat(
  "==================== RIEPILOGO BENCHMARK SPDE vs IW ====================\n"
)
cat(sprintf(
  "Ground truth -> sigma_e = %.2f | kappa = %.2f | sigma_beta = %.2f | e^||v|| = %.2f\n\n",
  truth$sigma_e,
  truth$kappa,
  truth$sigma_beta,
  exp(sqrt(truth$v1^2 + truth$v2^2))
))
print(summary_tab, row.names = FALSE)
cat(sprintf(
  "\nEsponente empirico (scala log-log) -> SPDE C++: ~ V^%.2f | IW denso: ~ V^%.2f\n",
  slope_spde,
  slope_iw
))

# --- 5. PLOT DIAGNOSTICI: ACCURATEZZA E SCALABILITÀ (SPDE C++ vs IW DENSO) ---
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1.2))

# PLOT 1: Accuratezza recupero campo medio mu (nessuna centratura: modello senza intercetta)
grid_cols <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A")[seq_len(n_grids)]
plot_limits <- range(c(all_mu_real, all_mu_post))
rmse_global <- sqrt(mean((all_mu_post - all_mu_real)^2))

plot(
  all_mu_real,
  all_mu_post,
  pch = 16,
  cex = 0.65,
  col = adjustcolor(grid_cols[all_grid_id], 0.65),
  xlab = "Vero mu",
  ylab = "Stima a posteriori (SPDE C++)",
  main = sprintf("Accuratezza mu (RMSE = %.3f)", rmse_global),
  xlim = plot_limits,
  ylim = plot_limits
)
abline(0, 1, col = "firebrick", lwd = 2, lty = 2)
legend(
  "topleft",
  legend = sprintf("V = %d", real_V_list),
  col = grid_cols,
  pch = 16,
  bty = "n",
  cex = 0.85
)

# PLOT 2: Tempo per singola iterazione Gibbs (scala lineare, ms/iter)
y_max_lin <- max(c(ms_per_iter_spde, ms_per_iter_iw))
plot(
  real_V_list,
  ms_per_iter_iw,
  type = "b",
  pch = 17,
  col = "firebrick",
  lwd = 2,
  xlab = "Numero di Vertici della Mesh (V)",
  ylab = "Tempo per iterazione Gibbs (ms)",
  main = "Costo per iterazione (SPDE vs IW)",
  ylim = c(0, y_max_lin * 1.08)
)
lines(
  real_V_list,
  ms_per_iter_spde,
  type = "b",
  pch = 16,
  col = "darkgreen",
  lwd = 2
)
legend(
  "topleft",
  legend = c(
    "Inverse-Wishart (denso, R)",
    "SPDE Anisotropo (C++, 3 catene)"
  ),
  col = c("firebrick", "darkgreen"),
  lty = 1,
  lwd = 2,
  pch = c(17, 16),
  bty = "n",
  cex = 0.85
)

# PLOT 3: Scalabilità in scala Log-Log con pendenze teoriche O(V^3) e O(V^1.5)
ref_o3 <- ms_per_iter_iw[n_grids] * (real_V_list / real_V_list[n_grids])^3.0
ref_o15 <- ms_per_iter_spde[n_grids] * (real_V_list / real_V_list[n_grids])^1.5
y_log_rg <- range(log10(c(ms_per_iter_spde, ms_per_iter_iw, ref_o3, ref_o15)))

plot(
  log10(real_V_list),
  log10(ms_per_iter_iw),
  type = "b",
  pch = 17,
  col = "firebrick",
  lwd = 2,
  xlab = expression(log[10](V)),
  ylab = expression(log[10]("ms / iterazione")),
  main = "Scalabilità Log-Log (SPDE vs IW)",
  ylim = y_log_rg
)
lines(
  log10(real_V_list),
  log10(ms_per_iter_spde),
  type = "b",
  pch = 16,
  col = "darkgreen",
  lwd = 2
)
lines(log10(real_V_list), log10(ref_o3), col = "firebrick", lty = 2, lwd = 1.6)
lines(log10(real_V_list), log10(ref_o15), col = "steelblue", lty = 2, lwd = 1.6)
legend(
  "topleft",
  legend = c(
    sprintf("IW denso (~ V^%.2f)", slope_iw),
    sprintf("SPDE C++ (~ V^%.2f)", slope_spde),
    expression("Riferimento " ~ O(V^3)),
    expression(
      "Riferimento " ~ O(
        V^{
          1.5
        }
      )
    )
  ),
  col = c("firebrick", "darkgreen", "firebrick", "steelblue"),
  lty = c(1, 1, 2, 2),
  lwd = c(2, 2, 1.6, 1.6),
  pch = c(17, 16, NA, NA),
  bty = "n",
  cex = 0.8
)

par(mfrow = c(1, 1))
