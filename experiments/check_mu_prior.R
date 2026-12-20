library(fmesher)
library(Matrix)

plot_spde_field_sphere <- function(
  mesh,
  beta_vector,
  main_title = "Spatial Field",
  n_lon = 180,
  n_lat = 90,
  zlim = c(-45, 45),
  add_coast = TRUE
) {
  lon_seq <- seq(-180, 180, length.out = n_lon)
  lat_seq <- seq(-90, 90, length.out = n_lat)
  grid_ll <- expand.grid(lon = lon_seq, lat = lat_seq)

  lon_rad <- grid_ll$lon * pi / 180
  lat_rad <- grid_ll$lat * pi / 180
  is_pole <- abs(grid_ll$lat) == 90

  loc_3d <- cbind(
    x = ifelse(is_pole, 0, cos(lat_rad) * cos(lon_rad)),
    y = ifelse(is_pole, 0, cos(lat_rad) * sin(lon_rad)),
    z = ifelse(is_pole, sign(grid_ll$lat), sin(lat_rad))
  )

  proj_vals <- fm_evaluate(mesh, loc = loc_3d, field = beta_vector)
  z_matrix <- matrix(proj_vals, nrow = n_lon, ncol = n_lat)

  col_palette <- hcl.colors(100, palette = "Spectral", rev = TRUE)
  if (is.null(zlim)) {
    zlim <- range(z_matrix, na.rm = TRUE)
  }

  # Evita buchi bianchi se una realizzazione supera zlim
  z_plot <- pmax(pmin(z_matrix, zlim[2]), zlim[1])

  image(
    lon_seq,
    lat_seq,
    z_plot,
    col = col_palette,
    zlim = zlim,
    asp = 1,
    main = main_title,
    xlab = "Lon",
    ylab = "Lat"
  )

  if (add_coast && requireNamespace("maps", quietly = TRUE)) {
    maps::map("world", add = TRUE, col = "grey25", lwd = 0.5)
  }

  invisible(list(lon = lon_seq, lat = lat_seq, z = z_matrix))
}


# 1. Precisione SPDE anisotropa su S^2 (verifica convenzione K12/v1 col tuo C++)
build_Q_sphere <- function(matrices, kappa, sigma, v1 = 0, v2 = 0) {
  v_norm <- sqrt(v1^2 + v2^2)
  if (v_norm < 1e-12) {
    h11 <- 1
    h22 <- 1
    h12 <- 0
  } else {
    c_v <- cosh(v_norm)
    s_v <- sinh(v_norm) / v_norm
    h11 <- c_v + s_v * v1
    h22 <- c_v - s_v * v1
    h12 <- s_v * v2
  }

  G_H <- h11 * matrices$K11 + h22 * matrices$K22 + h12 * matrices$K12
  C_inv <- Matrix::Diagonal(x = 1 / as.numeric(Matrix::diag(matrices$C)))
  M_mat <- (kappa^2) * matrices$C + G_H

  tau2 <- 1 / (4 * pi * kappa^2 * sigma^2)
  Matrix::forceSymmetric(tau2 * (M_mat %*% C_inv %*% M_mat))
}

# 2. Campionamento esatto da N(mu0, Q^{-1}) via Cholesky sparsa
sample_gmrf <- function(Q, z, mu0 = 15) {
  ch <- Matrix::Cholesky(Matrix::forceSymmetric(Q), perm = TRUE, LDL = FALSE)
  w <- Matrix::solve(ch, z, system = "Lt")
  x <- Matrix::solve(ch, w, system = "Pt")
  mu0 + as.numeric(x)
}

# 3. Confronto visivo di 6 prior candidate sulla sfera
mesh <- fm_rcdt_2d_inla(globe = 16)
matrices <- build_spde_matrices(mesh, manifold = "spherical")

candidates_v1 <- data.frame(
  kappa = c(1.5, 1.5, 1.5, 1.5),
  sigma = c(30, 30, 30, 25),
  v1 = c(0.7, 1.0, 1.2, 1.0),
  v2 = c(0.0, 0.0, 0.0, 0.0)
)

par(mfrow = c(2, 2), mar = c(3.2, 3.2, 2.8, 1))
for (i in seq_len(nrow(candidates_v1))) {
  p <- candidates_v1[i, ]
  Q_i <- build_Q_sphere(matrices, p$kappa, p$sigma, p$v1, p$v2)
  mu_draw <- sample_gmrf(Q_i, z_fixed, mu0 = 15)
  rng <- range(mu_draw)
  ttl <- sprintf(
    "k=%.1f, s=%d, v1=%.1f | [%.0f, %.0f] C",
    p$kappa,
    p$sigma,
    p$v1,
    rng[1],
    rng[2]
  )
  plot_spde_field_sphere(mesh, mu_draw, main_title = ttl, zlim = c(-45, 45))
}
par(mfrow = c(1, 1))

Q_check <- build_Q_sphere(matrices, kappa = 1.5, sigma = 30, v1 = 0.5, v2 = 0)
ch_check <- Matrix::Cholesky(Q_check, perm = TRUE, LDL = FALSE)
Z_mat <- matrix(rnorm(mesh$n * 200), nrow = mesh$n, ncol = 200)
draws <- 15 +
  as.matrix(
    Matrix::solve(
      ch_check,
      Matrix::solve(ch_check, Z_mat, system = "Lt"),
      system = "Pt"
    )
  )

cat(sprintf(
  "Min medio: %.1f °C | Max medio: %.1f °C | 95%% dei valori: [%.1f, %.1f] °C\n",
  mean(apply(draws, 2, min)),
  mean(apply(draws, 2, max)),
  quantile(draws, 0.025),
  quantile(draws, 0.975)
))
