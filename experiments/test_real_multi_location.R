# ==============================================================================
# MULTI-LOCATION VALIDATION - ANISOTROPIC SPDE PC-GIBBS SAMPLER (C++ BACKEND)
# ==============================================================================

# PER COMPILARE NON RUNNARE TUTTO -> ESEGUI QUESTO COMANDO SUCCESSIVO:
# source("experiments/test_real_multi_location.R")

devtools::load_all(compile = FALSE)
library(Matrix)
library(fmesher)
library(coda)
library(ggplot2)
library(grid)

# ------------------------------------------------------------------------------
# 0. CONFIGURAZIONE LOCALITÀ E PARAMETRI COMUNI
# ------------------------------------------------------------------------------
locations <- list(
  list(name = "Roma (Europa)",         short = "Roma",          center = c( 41.9028,   12.4964)),
  list(name = "Pacifico Equatoriale",  short = "Pacifico Eq.",  center = c(  0.0000, -140.0000)),
  list(name = "Ande Centrali",         short = "Ande Centrali", center = c(-20.0000,  -68.0000)),
  list(name = "Siberia (Novosibirsk)", short = "Novosibirsk",   center = c( 55.0000,   82.0000))
)

data_path            <- "data/climate_data.RData"
k_knn                <- 400L
max_edge_knn         <- c(0.092, 0.23)
offset_knn           <- c(0.05, 0.25)
cutoff_knn           <- 0.04
num_iteration        <- 5000L
num_burn_in          <- 1500L
n_grid               <- 80L
plot_single_location <- TRUE   # FALSE per mostrare solo le 3 figure comparative finali

# ------------------------------------------------------------------------------
# 1. HELPER MATEMATICI E GRAFICI
# ------------------------------------------------------------------------------
matern_nu1 <- function(u) {
  out <- rep(1.0, length(u))
  pos <- u > 1e-8
  out[pos] <- u[pos] * besselK(u[pos], nu = 1)
  out
}

row_var <- function(mat) {
  rowSums((mat - rowMeans(mat))^2) / (ncol(mat) - 1L)
}

make_sym_breaks <- function(lim_km) {
  half_span <- 0.5 * diff(lim_km)
  step_km <- if (half_span >= 1800) {
    1000
  } else if (half_span >= 900) {
    500
  } else if (half_span >= 600) {
    400
  } else {
    250
  }
  c(-step_km, 0, step_km)
}

make_ellipse_df <- function(kappa, v1, v2, scale_km, u_r, n_pts = 120L) {
  v_norm <- sqrt(v1^2 + v2^2)
  phi    <- 0.5 * atan2(v2, v1)
  a_km   <- (u_r / kappa) * exp( 0.5 * v_norm) * scale_km
  b_km   <- (u_r / kappa) * exp(-0.5 * v_norm) * scale_km
  t_seq  <- seq(0, 2 * pi, length.out = n_pts)
  xr     <- a_km * cos(t_seq)
  yr     <- b_km * sin(t_seq)
  data.frame(
    x = xr * cos(phi) - yr * sin(phi),
    y = xr * sin(phi) + yr * cos(phi)
  )
}

make_coastline_df <- function(real_data, xlim_km, ylim_km) {
  if (!requireNamespace("maps", quietly = TRUE)) {
    message("Pacchetto 'maps' non trovato: installalo con install.packages('maps') per mostrare la mappa.")
    return(data.frame(x = numeric(0), y = numeric(0), group = numeric(0)))
  }

  world <- ggplot2::map_data("world")
  lat0  <- unname(real_data$meta$ref_latlon["lat"])
  lon0  <- unname(real_data$meta$ref_latlon["lon"])
  proj  <- real_data$meta$projection

  # Esclude l'emisfero opposto prima di proiettare sul piano tangente
  rad   <- pi / 180
  cos_c <- sin(world$lat * rad) * sin(lat0 * rad) +
    cos(world$lat * rad) * cos(lat0 * rad) * cos((world$long - lon0) * rad)

  xy <- matrix(NA_real_, nrow = nrow(world), ncol = 2)
  keep_hemi <- which(cos_c > 0.1)
  xy[keep_hemi, ] <- project_to_plane(
    lat        = world$lat[keep_hemi],
    lon        = world$long[keep_hemi],
    lat0       = lat0,
    lon0       = lon0,
    projection = proj
  )

  df <- data.frame(x = xy[, 1], y = xy[, 2], group = world$group)

  # Spezza eventuali salti lungo l'antimeridiano (±180°)
  n <- nrow(df)
  if (n > 1L) {
    same_grp <- df$group[-1L] == df$group[-n]
    jump <- sqrt((df$x[-1L] - df$x[-n])^2 + (df$y[-1L] - df$y[-n])^2) > 500
    bad  <- which(same_grp & !is.na(jump) & jump) + 1L
    df$x[bad] <- NA_real_
    df$y[bad] <- NA_real_
  }

  pad <- 500
  near_box <- !is.na(df$x) & !is.na(df$y) &
    df$x >= (xlim_km[1] - pad) & df$x <= (xlim_km[2] + pad) &
    df$y >= (ylim_km[1] - pad) & df$y <= (ylim_km[2] + pad)
  keep_groups <- unique(df$group[near_box])
  df[df$group %in% keep_groups, , drop = FALSE]
}

add_real_map <- function(coast_df, line_col = "grey15", pt_col = "black") {
  center_df <- data.frame(x = 0, y = 0)
  layers <- list()
  if (nrow(coast_df) > 0L) {
    layers[[length(layers) + 1L]] <- geom_path(
      data = coast_df,
      aes(x = x, y = y, group = group),
      inherit.aes = FALSE,
      color = line_col,
      linewidth = 0.38,
      alpha = 0.8,
      na.rm = TRUE
    )
  }
  layers[[length(layers) + 1L]] <- geom_point(
    data = center_df,
    aes(x = x, y = y),
    inherit.aes = FALSE,
    shape = 4,
    stroke = 0.9,
    size = 2.0,
    color = pt_col
  )
  layers
}

compute_variogram_data <- function(coords_km, anom_emp, res_mat, theta_post, scale_km) {
  M  <- ncol(anom_emp)
  dx <- outer(coords_km[, 1], coords_km[, 1], "-")
  dy <- outer(coords_km[, 2], coords_km[, 2], "-")
  ut <- upper.tri(dx)

  dist_vec <- sqrt(dx[ut]^2 + dy[ut]^2)
  ang_abs  <- abs(atan2(abs(dy[ut]), abs(dx[ut])))
  is_ew    <- ang_abs <= (pi / 6)
  is_ns    <- ang_abs >= (pi / 3)

  sq_a <- rowSums(anom_emp^2)
  sv_a <- (outer(sq_a, sq_a, "+") - 2 * tcrossprod(anom_emp))[ut] / (2 * (M - 1))

  sq_r <- rowSums(res_mat^2)
  sv_r <- (outer(sq_r, sq_r, "+") - 2 * tcrossprod(res_mat))[ut] / (2 * M)

  max_h  <- 0.70 * max(dist_vec)
  breaks <- seq(0, max_h, length.out = 15L)
  bin_id <- cut(dist_vec, breaks = breaks, include.lowest = TRUE)

  bin_summary <- function(mask, sv, label) {
    idx <- which(mask)
    if (length(idx) == 0L) return(NULL)
    b  <- bin_id[idx]
    d  <- dist_vec[idx]
    v  <- sv[idx]
    sp <- split(seq_along(idx), b)
    rows <- lapply(sp, function(ii) {
      if (length(ii) < 25L) return(NULL)
      data.frame(h_km = mean(d[ii]), gamma = mean(v[ii]), serie = label)
    })
    do.call(rbind, rows)
  }

  emp_df <- rbind(
    bin_summary(is_ew, sv_a, "Est–Ovest"),
    bin_summary(is_ns, sv_a, "Nord–Sud"),
    bin_summary(rep(TRUE, length(dist_vec)), sv_r, "Residui")
  )

  h_grid <- seq(1e-3, max_h, length.out = 120L)
  h_unit <- h_grid / scale_km
  th_idx <- round(seq(1, nrow(theta_post), length.out = min(100L, nrow(theta_post))))

  g_ew_acc <- numeric(length(h_grid))
  g_ns_acc <- numeric(length(h_grid))
  for (s in th_idx) {
    kap <- theta_post[s, "kappa"]
    sb2 <- theta_post[s, "sigma_beta"]^2
    v1  <- theta_post[s, "v1"]
    v2  <- theta_post[s, "v2"]
    se2 <- theta_post[s, "sigma2_e"]

    vn  <- sqrt(v1^2 + v2^2)
    c0  <- cosh(vn)
    ss  <- if (vn < 1e-8) 1.0 + vn^2 / 6.0 else sinh(vn) / vn
    h11 <- c0 + v1 * ss
    h22 <- c0 - v1 * ss

    g_ew_acc <- g_ew_acc + se2 + sb2 * (1 - matern_nu1(kap * h_unit * sqrt(h22)))
    g_ns_acc <- g_ns_acc + se2 + sb2 * (1 - matern_nu1(kap * h_unit * sqrt(h11)))
  }

  theo_df <- rbind(
    data.frame(h_km = h_grid, gamma = g_ew_acc / length(th_idx), serie = "Est–Ovest"),
    data.frame(h_km = h_grid, gamma = g_ns_acc / length(th_idx), serie = "Nord–Sud")
  )

  list(emp = emp_df, theo = theo_df, sigma2_e = mean(theta_post[, "sigma2_e"]), max_h = max_h)
}

theme_map <- function() {
  theme_minimal(base_size = 10) +
    theme(
      panel.grid        = element_blank(),
      panel.border      = element_rect(color = "grey30", fill = NA, linewidth = 0.5),
      panel.spacing     = unit(0.9, "lines"),
      strip.text        = element_text(face = "bold", size = 9.5, margin = margin(b = 4)),
      plot.title        = element_text(face = "bold", hjust = 0.5, size = 10.5),
      plot.subtitle     = element_text(hjust = 0.5, size = 8.5, color = "grey35"),
      axis.text         = element_text(size = 8.5),
      legend.position   = "bottom",
      legend.title      = element_text(size = 8.5, face = "bold"),
      legend.text       = element_text(size = 8),
      legend.key.width  = unit(1.0, "cm"),
      legend.key.height = unit(0.28, "cm"),
      legend.margin     = margin(t = 2),
      plot.margin       = margin(6, 6, 4, 6)
    )
}

theme_clean <- function() {
  theme_minimal(base_size = 9.5) +
    theme(
      panel.grid        = element_blank(),
      panel.border      = element_rect(color = "grey30", fill = NA, linewidth = 0.45),
      plot.title        = element_text(face = "bold", hjust = 0.5, size = 10),
      plot.subtitle     = element_text(hjust = 0.5, size = 7.8, color = "grey30"),
      axis.text         = element_text(size = 8),
      legend.position   = "bottom",
      legend.title      = element_text(size = 8, face = "bold"),
      legend.text       = element_text(size = 7.5),
      legend.key.width  = unit(0.80, "cm"),
      legend.key.height = unit(0.24, "cm"),
      legend.margin     = margin(t = 1),
      plot.margin       = margin(5, 8, 4, 5)
    )
}

# Helper plot singolo anno (logica identica a test_real_spde_aniso.R)
plot_year_comparison <- function(year_label, obs_vec, spde_vec, diff_vec,
                                 base_grid, coast_df, xlim_km, ylim_km, loc_label) {
  lim_yr  <- max(0.2, ceiling(max(abs(c(obs_vec, spde_vec)), na.rm = TRUE) * 10) / 10)
  lim_df  <- max(0.2, ceiling(quantile(abs(diff_vec), 0.99, na.rm = TRUE) * 10) / 10)
  rmse_yr <- sqrt(mean(diff_vec^2, na.rm = TRUE))
  x_brks  <- make_sym_breaks(xlim_km)

  df_pair <- rbind(
    data.frame(base_grid, val = obs_vec,  panel = sprintf("Osservata %d", year_label)),
    data.frame(base_grid, val = spde_vec, panel = sprintf("Stimata SPDE %d", year_label))
  )
  df_pair$panel <- factor(df_pair$panel, levels = unique(df_pair$panel))

  df_diff <- data.frame(
    base_grid,
    val   = diff_vec,
    panel = sprintf("Oss. − SPDE (RMS %.2f °C)", rmse_yr)
  )

  p_pair <- ggplot(df_pair, aes(x = x, y = y)) +
    geom_raster(aes(fill = val), interpolate = TRUE) +
    geom_contour(aes(z = val), color = "grey15", alpha = 0.35, linewidth = 0.25, bins = 8, na.rm = TRUE) +
    add_real_map(coast_df, line_col = "grey15", pt_col = "black") +
    facet_wrap(~ panel, nrow = 1) +
    scale_fill_gradient2(
      low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
      midpoint = 0, limits = c(-lim_yr, lim_yr), oob = scales::squish,
      na.value = "grey95", name = "Anomalia (°C)"
    ) +
    scale_x_continuous(breaks = x_brks, expand = c(0, 0)) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 5), expand = c(0, 0)) +
    coord_fixed(xlim = xlim_km, ylim = ylim_km) +
    labs(x = sprintf("x (km da %s)", loc_label), y = sprintf("y (km da %s)", loc_label)) +
    theme_map()

  p_diff <- ggplot(df_diff, aes(x = x, y = y)) +
    geom_raster(aes(fill = val), interpolate = TRUE) +
    geom_contour(aes(z = val), color = "grey20", alpha = 0.30, linewidth = 0.22, bins = 6, na.rm = TRUE) +
    add_real_map(coast_df, line_col = "grey15", pt_col = "black") +
    facet_wrap(~ panel, nrow = 1) +
    scale_fill_gradient2(
      low = "#5E3C99", mid = "#F7F7F7", high = "#E66101",
      midpoint = 0, limits = c(-lim_df, lim_df), oob = scales::squish,
      na.value = "grey95", name = sprintf("Δ °C (±%.1f)", lim_df)
    ) +
    scale_x_continuous(breaks = x_brks, expand = c(0, 0)) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 5), expand = c(0, 0)) +
    coord_fixed(xlim = xlim_km, ylim = ylim_km) +
    labs(x = sprintf("x (km da %s)", loc_label), y = NULL) +
    theme_map()

  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    nrow = 1, ncol = 2, widths = grid::unit(c(2.05, 1.0), "null")
  )))
  print(p_pair, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p_diff, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
}

# Suite completa di visualizzazioni per singola località (test_real_spde_aniso.R)
plot_single_location_suite <- function(d) {
  # 1) Mesh & osservazioni
  par(mfrow = c(1, 1))
  plot(
    d$mesh,
    main = sprintf("%s — Planar Mesh & Observations (N = %d, V = %d)", d$name, d$N, d$V),
    asp = 1
  )
  polygon(d$boundary, border = "red", lwd = 2)
  points(d$coords_unit, pch = 16, cex = 0.5, col = adjustcolor("steelblue", 0.8))
  if (length(d$empty_idx) > 0L) {
    points(d$mesh$loc[d$empty_idx, 1:2, drop = FALSE], pch = 4, col = "darkorange", lwd = 1.8, cex = 0.85)
  }
  legend(
    "topright",
    legend = c(
      sprintf("Observations (N = %d)", d$N),
      "Domain boundary",
      if (length(d$empty_idx) > 0L) sprintf("Empty nodes (%d)", length(d$empty_idx))
    ),
    col = c("steelblue", "red", if (length(d$empty_idx) > 0L) "darkorange"),
    pch = c(16, NA, if (length(d$empty_idx) > 0L) 4),
    lty = c(NA, 1, if (length(d$empty_idx) > 0L) NA),
    lwd = c(NA, 2, if (length(d$empty_idx) > 0L) 2),
    bg = "white", cex = 0.82
  )

  # 2) Traceplot multi-chain in scala fisica
  num_chains <- length(d$chain_draws_list)
  chain_cols <- adjustcolor(c("grey25", "steelblue", "firebrick", "forestgreen")[seq_len(num_chains)], 0.75)

  plot_multi_trace <- function(vals_list, main, ylab) {
    all_v <- unlist(vals_list)
    yl    <- range(all_v, na.rm = TRUE)
    n_s   <- length(vals_list[[1]])
    x_it  <- seq.int(d$num_burn_in + 1L, d$num_burn_in + n_s)
    plot(x_it, vals_list[[1]], type = "l", col = chain_cols[1],
         xlab = "Iterazione (post burn-in)", ylab = ylab, main = main, ylim = yl)
    if (length(vals_list) > 1L) {
      for (ch in 2:length(vals_list)) {
        lines(x_it, vals_list[[ch]], col = chain_cols[ch])
      }
    }
  }

  par(mfrow = c(2, 3), mar = c(4, 4, 2.4, 1), oma = c(0, 0, 2, 0))
  plot_multi_trace(lapply(d$chain_draws_list, function(m) sqrt(m[, "sigma2_e"])),
                   "sigma_eps (°C)", "°C")
  plot_multi_trace(lapply(d$chain_draws_list, function(m) (sqrt(8) / m[, "kappa"]) * d$scale_km),
                   "Range rho (km)", "km")
  plot_multi_trace(lapply(d$chain_draws_list, function(m) m[, "sigma_beta"]),
                   "sigma_beta (°C)", "°C")
  plot_multi_trace(lapply(d$chain_draws_list, function(m) m[, "v1"]),
                   "Anisotropia v1", "v1")
  plot_multi_trace(lapply(d$chain_draws_list, function(m) m[, "v2"]),
                   "Anisotropia v2", "v2")
  plot_multi_trace(lapply(d$chain_draws_list, function(m) sqrt(m[, "v1"]^2 + m[, "v2"]^2)),
                   "Norma ||v||", "||v||")
  mtext(sprintf("Traceplot multi-chain — %s", d$name), outer = TRUE, font = 2, cex = 1.05)
  par(mfrow = c(1, 1), oma = c(0, 0, 0, 0))

  x_brks <- make_sym_breaks(d$xlim_km)

  # 3) FIGURA A: Fit campo medio (Scatter + Superficie m(s))
  df_scatter <- data.frame(obs = d$y_emp_mean, hat = d$mu_hat_obs)
  p_scatter <- ggplot(df_scatter, aes(x = obs, y = hat)) +
    geom_point(color = "royalblue", alpha = 0.7, size = 1.6) +
    geom_abline(slope = 1, intercept = 0, color = "firebrick", linetype = "dashed", linewidth = 0.8) +
    coord_equal() +
    labs(
      title    = sprintf("Fit campo medio — %s", d$short),
      subtitle = sprintf("RMSE = %.3f °C (%d–%d)", d$rmse_mu, min(d$years), max(d$years)),
      x        = "Media osservata (°C)",
      y        = "Stima a posteriori Phi * mu (°C)"
    ) +
    theme_map()

  df_mu <- data.frame(d$base_grid, val = d$mu_grid_vec)
  p_mu <- ggplot(df_mu, aes(x = x, y = y)) +
    geom_raster(aes(fill = val), interpolate = TRUE) +
    geom_contour(aes(z = val), color = "grey15", alpha = 0.35, linewidth = 0.25, bins = 8, na.rm = TRUE) +
    add_real_map(d$coast_df, line_col = "grey10", pt_col = "black") +
    scale_fill_gradientn(colors = hcl.colors(41, "YlOrRd", rev = TRUE),
                         na.value = "grey95", name = "Temp. media (°C)") +
    scale_x_continuous(breaks = x_brks, expand = c(0, 0)) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 5), expand = c(0, 0)) +
    coord_fixed(xlim = d$xlim_km, ylim = d$ylim_km) +
    labs(
      title    = "Superficie media stimata m(s)",
      subtitle = sprintf("Dominio %.0f km su %s", d$scale_km, d$short),
      x = sprintf("x (km da %s)", d$short), y = sprintf("y (km da %s)", d$short)
    ) +
    theme_map()

  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow = 1, ncol = 2)))
  print(p_scatter, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p_mu,      vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))

  # 4) FIGURA B & C: Confronto anno più freddo e anno più caldo
  plot_year_comparison(
    year_label = d$year_cold,
    obs_vec    = d$obs_cold_vec,
    spde_vec   = d$spde_cold_vec,
    diff_vec   = d$diff_cold_vec,
    base_grid  = d$base_grid,
    coast_df   = d$coast_df,
    xlim_km    = d$xlim_km,
    ylim_km    = d$ylim_km,
    loc_label  = d$short
  )
  plot_year_comparison(
    year_label = d$year_warm,
    obs_vec    = d$obs_warm_vec,
    spde_vec   = d$spde_warm_vec,
    diff_vec   = d$diff_warm_vec,
    base_grid  = d$base_grid,
    coast_df   = d$coast_df,
    xlim_km    = d$xlim_km,
    ylim_km    = d$ylim_km,
    loc_label  = d$short
  )

  # 5) FIGURA D: Mappe di incertezza a posteriori continua (SD)
  df_sd  <- data.frame(d$base_grid, sd_f = d$sd_f_warm_vec, sd_a = d$sd_a_warm_vec)
  obs_df <- data.frame(x = d$coords_km[, 1], y = d$coords_km[, 2])

  cap_f <- as.numeric(quantile(df_sd$sd_f, 0.98, na.rm = TRUE))
  lim_f <- c(min(df_sd$sd_f, na.rm = TRUE), cap_f)
  lim_a <- range(df_sd$sd_a, na.rm = TRUE)

  p_sd_f <- ggplot(df_sd, aes(x = x, y = y)) +
    geom_raster(aes(fill = sd_f), interpolate = TRUE) +
    geom_contour(aes(z = sd_f), color = "white", alpha = 0.35, linewidth = 0.22,
                 breaks = pretty(lim_f, n = 5), na.rm = TRUE) +
    geom_point(data = obs_df, aes(x = x, y = y), size = 0.28, alpha = 0.22, color = "black") +
    add_real_map(d$coast_df, line_col = "cyan3", pt_col = "cyan2") +
    scale_fill_viridis_c(
      option = "magma", direction = -1,
      limits = lim_f, oob = scales::squish, na.value = "grey95", name = "SD (°C)"
    ) +
    scale_x_continuous(breaks = x_brks, expand = c(0, 0)) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 5), expand = c(0, 0)) +
    coord_fixed(xlim = d$xlim_km, ylim = d$ylim_km) +
    labs(
      title    = sprintf("%s — SD campo totale f_%d(s)", d$short, d$year_warm),
      subtitle = sprintf("Media %.3f °C (scala 98° pct: %.2f °C)", mean(df_sd$sd_f, na.rm = TRUE), cap_f),
      x = sprintf("x (km da %s)", d$short), y = sprintf("y (km da %s)", d$short)
    ) +
    theme_map()

  p_sd_a <- ggplot(df_sd, aes(x = x, y = y)) +
    geom_raster(aes(fill = sd_a), interpolate = TRUE) +
    geom_contour(aes(z = sd_a), color = "white", alpha = 0.35, linewidth = 0.22, bins = 6, na.rm = TRUE) +
    geom_point(data = obs_df, aes(x = x, y = y), size = 0.28, alpha = 0.22, color = "black") +
    add_real_map(d$coast_df, line_col = "cyan3", pt_col = "cyan2") +
    scale_fill_viridis_c(
      option = "magma", direction = -1,
      limits = lim_a, na.value = "grey95", name = "SD (°C)"
    ) +
    scale_x_continuous(breaks = x_brks, expand = c(0, 0)) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 5), expand = c(0, 0)) +
    coord_fixed(xlim = d$xlim_km, ylim = d$ylim_km) +
    labs(
      title    = sprintf("%s — SD anomalia %d (f − m)", d$short, d$year_warm),
      subtitle = sprintf("Media %.3f °C (range %.2f–%.2f °C)", mean(df_sd$sd_a, na.rm = TRUE), lim_a[1], lim_a[2]),
      x = sprintf("x (km da %s)", d$short), y = NULL
    ) +
    theme_map()

  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow = 1, ncol = 2)))
  print(p_sd_f, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p_sd_a, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
}

# ------------------------------------------------------------------------------
# 2. ESECUZIONE PIPELINE SULLE 4 LOCALITÀ (STESSA LOGICA DI test_real_spde_aniso)
# ------------------------------------------------------------------------------
results_list <- vector("list", length(locations))
summary_rows <- vector("list", length(locations))
forest_rows  <- vector("list", length(locations))

for (i in seq_along(locations)) {
  loc <- locations[[i]]
  cat(sprintf(
    "\n==============================================================================\n[%d/%d] %s (lat = %.4f, lon = %.4f)\n==============================================================================\n",
    i, length(locations), loc$name, loc$center[1], loc$center[2]
  ))
  set.seed(42L + i)

  # --- 2.1 Caricamento dati reali (nessuna centratura su Y_mat) ---
  real_data <- prepare_real_planar_data(
    path          = data_path,
    center        = loc$center,
    shape         = "knn",
    k             = k_knn,
    scale_to_unit = TRUE,
    build_mesh    = TRUE,
    max_edge      = max_edge_knn,
    offset        = offset_knn,
    cutoff        = cutoff_knn
  )

  Y_mat    <- as.matrix(real_data$y_mat)
  Phi      <- as(real_data$Phi, "dgCMatrix")
  mesh     <- real_data$mesh
  years    <- real_data$years
  scale_km <- real_data$meta$scale_factor_km

  N <- nrow(Y_mat)
  M <- ncol(Y_mat)
  V <- mesh$n
  empty_idx   <- which(Matrix::colSums(Phi) == 0)
  empty_nodes <- length(empty_idx)
  t_mean_raw  <- mean(Y_mat)

  cat(sprintf(
    "Dati reali caricati -> N oss: %d | V nodi mesh: %d (%.1f oss/nodo) | M anni: %d (%d-%d) | Nodi vuoti (buffer): %d | T_media: %+.2f °C\n",
    N, V, N / V, M, min(years), max(years), empty_nodes, t_mean_raw
  ))
  stopifnot(max(abs(Matrix::rowSums(Phi) - 1)) < 1e-10)

  # --- 2.2 Assemblaggio matrici SPDE anisotrope ---
  spde_matrices <- build_spde_matrices(mesh, manifold = "planar")
  if (!all(c("C", "K11", "K12", "K22") %in% names(spde_matrices))) {
    stop(
      "build_spde_matrices() ha restituito: ", paste(names(spde_matrices), collapse = ", "),
      ". Attese C, K11, K12, K22 -> controlla R/matrix_assembler.R e rilancia Rcpp::compileAttributes()."
    )
  }

  Gx    <- as(spde_matrices$K11, "dgCMatrix")
  Gy    <- as(spde_matrices$K22, "dgCMatrix")
  Gxy   <- as(spde_matrices$K12, "dgCMatrix")
  C_vec <- as.numeric(Matrix::diag(spde_matrices$C))

  # --- 2.3 Esecuzione Gibbs Sampler C++ (multi-chain) ---
  cat("[R] Avvio C++ Gibbs Engine...\n")
  t0 <- proc.time()
  fit <- .run_gibbs_sampler_cpp(
    Phi         = Phi,
    Y           = Y_mat,
    Gx          = Gx,
    Gy          = Gy,
    Gxy         = Gxy,
    C           = C_vec,
    num_iters   = num_iteration,
    num_burn_in = num_burn_in
  )
  elapsed    <- (proc.time() - t0)[["elapsed"]]
  num_chains <- length(fit)
  cat(sprintf(
    "[R] C++ Sampler completato in %.2f s | Catene: %d | Iterazioni/catena: %d (burn-in: %d)\n",
    elapsed, num_chains, num_iteration, num_burn_in
  ))

  # --- 2.4 Diagnostica MCMC (coda, ESS, R-hat, accettazione MH) ---
  chain_draws_list <- lapply(fit, function(chain) {
    th_mat <- do.call(rbind, chain$theta)
    colnames(th_mat) <- c("kappa", "sigma_beta", "v1", "v2")
    s2_vec <- as.numeric(unlist(chain$sigma_epsilon))
    cbind(th_mat, sigma2_e = s2_vec)
  })
  mcmc_post  <- coda::mcmc.list(lapply(chain_draws_list, coda::mcmc, start = num_burn_in + 1L))
  theta_post <- do.call(rbind, chain_draws_list)

  ess_vec  <- coda::effectiveSize(mcmc_post)
  ess_min  <- min(ess_vec)
  rhat_max <- if (num_chains > 1L) max(coda::gelman.diag(mcmc_post, autoburnin = FALSE)$psrf[, 1]) else NA_real_

  acc_mh <- mean(unlist(lapply(fit, function(ch) {
    if (is.null(ch$theta_accept)) return(NA_real_)
    v <- as.numeric(unlist(ch$theta_accept))
    if (length(v) > num_burn_in) v[(num_burn_in + 1L):length(v)] else v
  })), na.rm = TRUE)

  cat("\nEffective Sample Size (ESS totale):\n")
  print(round(ess_vec, 1))
  if (num_chains > 1L) {
    cat("\nGelman-Rubin diagnostic (R-hat):\n")
    print(coda::gelman.diag(mcmc_post, autoburnin = FALSE))
  }
  if (is.finite(acc_mh)) {
    cat(sprintf("Tasso accettazione MH post burn-in: %.1f%%\n", 100 * acc_mh))
  }

  # Grandezze fisiche derivate
  kap_p   <- theta_post[, "kappa"]
  sb_p    <- theta_post[, "sigma_beta"]
  v1_p    <- theta_post[, "v1"]
  v2_p    <- theta_post[, "v2"]
  se_p    <- sqrt(theta_post[, "sigma2_e"])
  rho_p   <- (sqrt(8) / kap_p) * scale_km
  vn_p    <- sqrt(v1_p^2 + v2_p^2)
  ratio_p <- exp(vn_p)
  ang_deg <- (0.5 * atan2(mean(v2_p), mean(v1_p))) * (180 / pi)

  cat(sprintf("\n=== RIEPILOGO FISICO A POSTERIORI — %s (MEDIE & IC 95%%) ===\n", loc$name))
  cat(sprintf("sigma_eps   (°C)   : mean = %.4f | IC 95%% = [%.4f, %.4f]\n",
              mean(se_p), quantile(se_p, 0.025), quantile(se_p, 0.975)))
  cat(sprintf("sigma_beta  (°C)   : mean = %.4f | IC 95%% = [%.4f, %.4f]\n",
              mean(sb_p), quantile(sb_p, 0.025), quantile(sb_p, 0.975)))
  cat(sprintf("kappa       (unit) : mean = %.4f | IC 95%% = [%.4f, %.4f]\n",
              mean(kap_p), quantile(kap_p, 0.025), quantile(kap_p, 0.975)))
  cat(sprintf("rho         (km)   : mean = %.1f   | IC 95%% = [%.1f, %.1f]\n",
              mean(rho_p), quantile(rho_p, 0.025), quantile(rho_p, 0.975)))
  cat(sprintf("||v||              : mean = %.4f | IC 95%% = [%.4f, %.4f]\n",
              mean(vn_p), quantile(vn_p, 0.025), quantile(vn_p, 0.975)))
  cat(sprintf("aniso ratio e^||v||: mean = %.3f  | IC 95%% = [%.3f, %.3f]\n",
              mean(ratio_p), quantile(ratio_p, 0.025), quantile(ratio_p, 0.975)))
  cat(sprintf("direzione princ.   : %.1f° (0° = Est-Ovest, ±90° = Nord-Sud)\n", ang_deg))

  # --- 2.5 Campo medio m(s) e selezione anni estremi ---
  mu_samples_mat <- do.call(rbind, lapply(fit, function(chain) do.call(rbind, chain$mu)))
  mu_post_mean   <- rowMeans(t(mu_samples_mat))
  mu_hat_obs     <- as.numeric(Phi %*% mu_post_mean)
  y_emp_mean     <- rowMeans(Y_mat)
  anom_emp_obs   <- sweep(Y_mat, 1, y_emp_mean, "-")
  rmse_mu        <- sqrt(mean((y_emp_mean - mu_hat_obs)^2))

  mean_emp_by_year <- colMeans(anom_emp_obs)
  idx_cold <- which.min(mean_emp_by_year)
  idx_warm <- which.max(mean_emp_by_year)
  idx_ext  <- which.max(abs(mean_emp_by_year))

  cat(sprintf("\nRMSE campo medio (osservato vs Phi*mu_hat): %.3f °C\n", rmse_mu))
  cat(sprintf(
    "Anni estremi selezionati -> Freddo: %d (%+.2f °C) | Caldo: %d (%+.2f °C)\n",
    years[idx_cold], mean_emp_by_year[idx_cold],
    years[idx_warm], mean_emp_by_year[idx_warm]
  ))

  # --- 2.6 Predizione continua (80x80) e incertezza a posteriori (varianza totale) ---
  x_seq_unit <- seq(min(real_data$boundary[, 1]), max(real_data$boundary[, 1]), length.out = n_grid)
  y_seq_unit <- seq(min(real_data$boundary[, 2]), max(real_data$boundary[, 2]), length.out = n_grid)
  grid_unit  <- as.matrix(expand.grid(x = x_seq_unit, y = y_seq_unit))
  base_grid  <- expand.grid(x = x_seq_unit * scale_km, y = y_seq_unit * scale_km)

  mesh_obs <- if (exists("fm_delaunay_2d", envir = asNamespace("fmesher"))) {
    fmesher::fm_delaunay_2d(real_data$coords)
  } else {
    fmesher::fm_rcdt_2d_inla(loc = real_data$coords)
  }
  A_obs     <- fmesher::fm_basis(mesh_obs, loc = grid_unit)
  extra_obs <- setdiff(seq_len(mesh_obs$n), mesh_obs$idx$loc)
  in_hull   <- Matrix::rowSums(A_obs) > 0.999
  if (length(extra_obs) > 0L) {
    in_hull <- in_hull & (Matrix::rowSums(A_obs[, extra_obs, drop = FALSE]) < 1e-8)
  }

  Phi_grid_all <- as.matrix(fmesher::fm_basis(mesh, loc = grid_unit))
  in_mesh      <- in_hull
  if (length(empty_idx) > 0L) {
    in_mesh <- in_mesh & (rowSums(Phi_grid_all[, empty_idx, drop = FALSE]) < 1e-6)
  }
  Phi_grid_in <- Phi_grid_all[in_mesh, , drop = FALSE]
  n_in        <- nrow(Phi_grid_in)

  # Allineamento esatto catena per catena tra mu (thinnato) e theta/sigma2_e
  aligned_mu_list <- vector("list", num_chains)
  aligned_th_list <- vector("list", num_chains)
  for (ch in seq_len(num_chains)) {
    mu_ch  <- do.call(rbind, fit[[ch]]$mu)
    th_ch  <- chain_draws_list[[ch]]
    n_m    <- nrow(mu_ch)
    n_t    <- nrow(th_ch)
    th_idx <- round(seq(n_t / n_m, n_t, length.out = n_m))
    aligned_mu_list[[ch]] <- t(mu_ch)
    aligned_th_list[[ch]] <- th_ch[th_idx, , drop = FALSE]
  }
  mu_aligned <- do.call(cbind, aligned_mu_list) # V x n_sub
  th_aligned <- do.call(rbind, aligned_th_list) # n_sub x 5
  n_sub      <- nrow(th_aligned)

  PtP <- Matrix::crossprod(Phi)
  PtY <- as.matrix(Matrix::crossprod(Phi, Y_mat))

  cond_var_acc  <- numeric(n_in)
  mu_grid_draws <- matrix(0, nrow = n_in, ncol = n_sub)
  a_cold_draws  <- matrix(0, nrow = n_in, ncol = n_sub)
  a_warm_draws  <- matrix(0, nrow = n_in, ncol = n_sub)
  f_warm_draws  <- matrix(0, nrow = n_in, ncol = n_sub)
  beta_all_acc  <- matrix(0, nrow = V, ncol = M)

  for (j in seq_len(n_sub)) {
    mu_s <- mu_aligned[, j]
    Q_th <- build_precision_matrix(
      spde_matrices = spde_matrices,
      kappa         = th_aligned[j, "kappa"],
      sigma_beta    = th_aligned[j, "sigma_beta"],
      v1            = th_aligned[j, "v1"],
      v2            = th_aligned[j, "v2"]
    )
    inv_s2     <- 1 / th_aligned[j, "sigma2_e"]
    Q_post     <- Matrix::forceSymmetric(inv_s2 * PtP + Q_th)
    Sigma_post <- as.matrix(Matrix::solve(Q_post))

    # Varianza condizionale di phi(s)^T beta_i sui punti interni
    cond_var_acc <- cond_var_acc + rowSums((Phi_grid_in %*% Sigma_post) * Phi_grid_in)

    # Medie condizionali di tutte le anomalie (V x M) rispetto a mu_s
    rhs_all      <- inv_s2 * sweep(PtY, 1, as.numeric(PtP %*% mu_s), "-")
    m_anom       <- Sigma_post %*% rhs_all
    beta_all_acc <- beta_all_acc + sweep(m_anom, 1, mu_s, "+")

    mu_g <- as.numeric(Phi_grid_in %*% mu_s)
    mu_grid_draws[, j] <- mu_g
    a_cold_draws[, j]  <- as.numeric(Phi_grid_in %*% m_anom[, idx_cold])
    a_warm_draws[, j]  <- as.numeric(Phi_grid_in %*% m_anom[, idx_warm])
    f_warm_draws[, j]  <- mu_g + a_warm_draws[, j]
  }

  beta_post_mean <- beta_all_acc / n_sub
  f_all_obs      <- as.matrix(Phi %*% beta_post_mean)
  res_mat        <- Y_mat - f_all_obs
  rmse_all       <- sqrt(mean(res_mat^2))
  rmse_2007      <- if (2007L %in% years) {
    idx_07 <- which(years == 2007L)[1]
    sqrt(mean((Y_mat[, idx_07] - f_all_obs[, idx_07])^2))
  } else {
    NA_real_
  }

  cat(sprintf(
    "In-sample RMSE campo totale -> tutti gli anni: %.3f °C | anno 2007: %.3f °C (n_sub = %d draw allineati)\n",
    rmse_all, rmse_2007, n_sub
  ))

  fill_grid <- function(v_in) {
    out <- rep(NA_real_, nrow(grid_unit))
    out[in_mesh] <- v_in
    out
  }
  E_cond_var <- cond_var_acc / n_sub

  mu_grid_vec   <- fill_grid(rowMeans(mu_grid_draws))
  spde_cold_vec <- fill_grid(rowMeans(a_cold_draws))
  spde_warm_vec <- fill_grid(rowMeans(a_warm_draws))
  sd_f_warm_vec <- fill_grid(sqrt(E_cond_var + row_var(f_warm_draws)))
  sd_a_warm_vec <- fill_grid(sqrt(E_cond_var + row_var(a_warm_draws)))

  # Anomalia dell'anno più estremo (coerente con il modello f_t - m)
  anom_ext_vec <- if (idx_ext == idx_warm) spde_warm_vec else spde_cold_vec

  mean_s2_e <- mean(theta_post[, "sigma2_e"])
  sd_f_mean <- mean(sd_f_warm_vec, na.rm = TRUE)
  sd_a_mean <- mean(sd_a_warm_vec, na.rm = TRUE)
  cat(sprintf("\n=== INCERTEZZA A POSTERIORI CONTINUA (ANNO %d, GRIGLIA %dx%d) ===\n",
              years[idx_warm], n_grid, n_grid))
  cat(sprintf("SD campo latente f(s)   -> media: %.3f °C | 98° pct: %.3f °C | max bordo: %.3f °C\n",
              sd_f_mean,
              quantile(sd_f_warm_vec, 0.98, na.rm = TRUE),
              max(sd_f_warm_vec, na.rm = TRUE)))
  cat(sprintf("SD anomalia f(s) - m(s) -> media: %.3f °C | range: [%.3f, %.3f] °C\n",
              sd_a_mean,
              min(sd_a_warm_vec, na.rm = TRUE),
              max(sd_a_warm_vec, na.rm = TRUE)))
  cat(sprintf("SD predittiva Y*(s)     -> media: %.3f °C (include sigma_eps = %.3f °C)\n",
              mean(sqrt(sd_f_warm_vec^2 + mean_s2_e), na.rm = TRUE), sqrt(mean_s2_e)))

  # Interpolazione P1 delle osservazioni per confronto visivo con SPDE
  interp_obs_to_grid <- function(vals_obs) {
    v_nodes <- numeric(mesh_obs$n)
    v_nodes[mesh_obs$idx$loc] <- vals_obs
    out <- as.numeric(A_obs %*% v_nodes)
    out[!in_mesh] <- NA_real_
    out
  }
  obs_cold_vec  <- interp_obs_to_grid(anom_emp_obs[, idx_cold])
  obs_warm_vec  <- interp_obs_to_grid(anom_emp_obs[, idx_warm])
  diff_cold_vec <- obs_cold_vec - spde_cold_vec
  diff_warm_vec <- obs_warm_vec - spde_warm_vec

  # --- 2.7 Coste, ellissi adattive e semivariogrammi direzionali ---
  coords_km <- real_data$coords * scale_km
  xlim_km   <- range(base_grid$x)
  ylim_km   <- range(base_grid$y)
  coast_df  <- make_coastline_df(real_data, xlim_km, ylim_km)
  vario     <- compute_variogram_data(coords_km, anom_emp_obs, res_mat, theta_post, scale_km)

  r_dom <- 0.5 * min(diff(xlim_km), diff(ylim_km))
  kap_m <- mean(kap_p); v1_m <- mean(v1_p); v2_m <- mean(v2_p)
  vn_m  <- sqrt(v1_m^2 + v2_m^2)
  phi_m <- 0.5 * atan2(v2_m, v1_m)

  target_a_km <- 0.42 * r_dom
  u_loc       <- (target_a_km / scale_km) * kap_m * exp(-0.5 * vn_m)
  r_corr_loc  <- matern_nu1(u_loc)

  ell_idx <- round(seq(1, nrow(theta_post), length.out = 45L))
  ell_spaghetti <- do.call(rbind, lapply(seq_along(ell_idx), function(k) {
    s  <- ell_idx[k]
    df <- make_ellipse_df(kap_p[s], v1_p[s], v2_p[s], scale_km, u_loc)
    df$draw <- k
    df
  }))
  ell_mean <- make_ellipse_df(kap_m, v1_m, v2_m, scale_km, u_loc)
  a_m      <- (u_loc / kap_m) * exp(0.5 * vn_m) * scale_km
  axis_df  <- data.frame(
    x    = -a_m * cos(phi_m), y    = -a_m * sin(phi_m),
    xend =  a_m * cos(phi_m), yend =  a_m * sin(phi_m)
  )

  # --- 2.8 Plot completi per singola località (logica test_real_spde_aniso.R) ---
  if (isTRUE(plot_single_location)) {
    plot_single_location_suite(list(
      name             = loc$name,
      short            = loc$short,
      mesh             = mesh,
      boundary         = real_data$boundary,
      coords_unit      = real_data$coords,
      coords_km        = coords_km,
      empty_idx        = empty_idx,
      N                = N,
      V                = V,
      years            = years,
      scale_km         = scale_km,
      num_burn_in      = num_burn_in,
      chain_draws_list = chain_draws_list,
      y_emp_mean       = y_emp_mean,
      mu_hat_obs       = mu_hat_obs,
      rmse_mu          = rmse_mu,
      base_grid        = base_grid,
      xlim_km          = xlim_km,
      ylim_km          = ylim_km,
      coast_df         = coast_df,
      mu_grid_vec      = mu_grid_vec,
      year_cold        = years[idx_cold],
      year_warm        = years[idx_warm],
      obs_cold_vec     = obs_cold_vec,
      spde_cold_vec    = spde_cold_vec,
      diff_cold_vec    = diff_cold_vec,
      obs_warm_vec     = obs_warm_vec,
      spde_warm_vec    = spde_warm_vec,
      diff_warm_vec    = diff_warm_vec,
      sd_f_warm_vec    = sd_f_warm_vec,
      sd_a_warm_vec    = sd_a_warm_vec
    ))
  }

  # --- 2.9 Salvataggio output per il confronto multi-località ---
  summary_rows[[i]] <- data.frame(
    Localita   = loc$name,
    T_media    = round(t_mean_raw, 1),
    Diam_km    = round(scale_km, 0),
    R_hat      = round(rhat_max, 2),
    ESS_min    = round(ess_min, 0),
    Acc_MH     = round(100 * acc_mh, 1),
    sigma_eps  = round(mean(se_p), 3),
    sigma_beta = round(mean(sb_p), 3),
    rho_km     = round(mean(rho_p), 0),
    aniso_mean = round(mean(ratio_p), 2),
    aniso_lo   = round(quantile(ratio_p, 0.025), 2),
    aniso_hi   = round(quantile(ratio_p, 0.975), 2),
    angolo_deg = round(ang_deg, 1),
    RMSE_tot   = round(rmse_all, 3),
    RMSE_mu    = round(rmse_mu, 3),
    SD_f       = round(sd_f_mean, 3),
    SD_a       = round(sd_a_mean, 3),
    stringsAsFactors = FALSE
  )

  make_f_row <- function(param_lab, vec) {
    data.frame(
      Localita = loc$name,
      Param    = param_lab,
      Mean     = mean(vec),
      Lo       = as.numeric(quantile(vec, 0.025)),
      Hi       = as.numeric(quantile(vec, 0.975)),
      stringsAsFactors = FALSE
    )
  }
  forest_rows[[i]] <- rbind(
    make_f_row("sigma_eps (°C)",      se_p),
    make_f_row("sigma_beta (°C)",     sb_p),
    make_f_row("Range rho (km)",      rho_p),
    make_f_row("Anisotropia e^||v||", ratio_p)
  )

  results_list[[i]] <- list(
    name          = loc$name,
    year_ext      = years[idx_ext],
    base_grid     = base_grid,
    anom_vec      = anom_ext_vec,
    xlim_km       = xlim_km,
    ylim_km       = ylim_km,
    coast_df      = coast_df,
    ell_spaghetti = ell_spaghetti,
    ell_mean      = ell_mean,
    axis_df       = axis_df,
    r_corr_loc    = r_corr_loc,
    rho_mean      = mean(rho_p),
    ratio_mean    = mean(ratio_p),
    ang_deg       = ang_deg,
    vario         = vario
  )
}

# ------------------------------------------------------------------------------
# 3. TABELLA COMPARATIVA IN CONSOLE
# ------------------------------------------------------------------------------
summary_tab <- do.call(rbind, summary_rows)
rownames(summary_tab) <- NULL
cat("\n================= CONFRONTO MULTI-LOCALITÀ (KNN BILANCIATA) =================\n")
print(summary_tab, row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. FIGURA 1: FOREST PLOT MULTIPARAMETRO
# ------------------------------------------------------------------------------
forest_df  <- do.call(rbind, forest_rows)
loc_levels <- vapply(locations, `[[`, character(1), "name")
forest_df$Localita <- factor(forest_df$Localita, levels = rev(loc_levels))
forest_df$Param <- factor(
  forest_df$Param,
  levels = c("sigma_eps (°C)", "sigma_beta (°C)", "Range rho (km)", "Anisotropia e^||v||")
)

ref_df <- data.frame(
  Param = factor("Anisotropia e^||v||", levels = levels(forest_df$Param)),
  xint  = 1.0
)

fmt_compact <- function(x) {
  ifelse(abs(x) >= 1000, paste0(round(x / 1000, 1), "k"), format(x, trim = TRUE))
}

p_forest <- ggplot(forest_df, aes(x = Mean, y = Localita, color = Localita)) +
  geom_vline(data = ref_df, aes(xintercept = xint), linetype = "dashed", color = "grey45") +
  geom_errorbar(aes(xmin = Lo, xmax = Hi), orientation = "y", width = 0.22, linewidth = 0.85) +
  geom_point(size = 2.6) +
  facet_wrap(~ Param, scales = "free_x", nrow = 1) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 3), labels = fmt_compact) +
  scale_color_brewer(palette = "Dark2", guide = "none") +
  labs(
    title    = "Confronto parametri fisici a posteriori tra regimi climatici (KNN bilanciata)",
    subtitle = "Medie a posteriori e IC 95% (tratteggio: isotropia perfetta e^||v|| = 1)",
    x = NULL, y = NULL
  ) +
  theme_clean() +
  theme(
    panel.spacing      = unit(1.1, "lines"),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.3),
    strip.text         = element_text(face = "bold", size = 9),
    axis.text.y        = element_text(face = "bold", size = 8.5)
  )

print(p_forest)

# ------------------------------------------------------------------------------
# 5. FIGURA 2: GRIGLIA 2x2 MAPPE DI ANOMALIA (f_t - m) + ELLISSI ADATTIVE
# ------------------------------------------------------------------------------
make_aniso_map_plot <- function(res) {
  df_map <- data.frame(res$base_grid, val = res$anom_vec)
  lim_v  <- max(0.3, ceiling(max(abs(df_map$val), na.rm = TRUE) * 10) / 10)
  brks_x <- make_sym_breaks(res$xlim_km)
  brks_y <- make_sym_breaks(res$ylim_km)

  p <- ggplot(df_map, aes(x = x, y = y)) +
    geom_raster(aes(fill = val), interpolate = TRUE) +
    geom_contour(aes(z = val), color = "grey20", alpha = 0.28, linewidth = 0.22, bins = 7, na.rm = TRUE)

  if (nrow(res$coast_df) > 0L) {
    p <- p + geom_path(
      data = res$coast_df, aes(x = x, y = y, group = group),
      inherit.aes = FALSE, color = "grey20", linewidth = 0.32, alpha = 0.75, na.rm = TRUE
    )
  }

  r_str <- if (res$r_corr_loc > 0.98) sprintf("%.3f", res$r_corr_loc) else sprintf("%.2f", res$r_corr_loc)

  p +
    geom_path(
      data = res$ell_spaghetti, aes(x = x, y = y, group = draw),
      inherit.aes = FALSE, color = "black", linewidth = 0.25, alpha = 0.14
    ) +
    geom_path(
      data = res$ell_mean, aes(x = x, y = y),
      inherit.aes = FALSE, color = "gold2", linewidth = 1.35
    ) +
    geom_path(
      data = res$ell_mean, aes(x = x, y = y),
      inherit.aes = FALSE, color = "black", linewidth = 0.55
    ) +
    geom_segment(
      data = res$axis_df, aes(x = x, y = y, xend = xend, yend = yend),
      inherit.aes = FALSE, color = "black", linewidth = 0.65, linetype = "dashed"
    ) +
    geom_point(
      data = data.frame(x = 0, y = 0), aes(x = x, y = y),
      inherit.aes = FALSE, shape = 4, stroke = 0.9, size = 1.9, color = "black"
    ) +
    scale_fill_gradient2(
      low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
      midpoint = 0, limits = c(-lim_v, lim_v), oob = scales::squish,
      na.value = "grey95", name = "Anom. (°C)"
    ) +
    scale_x_continuous(breaks = brks_x, expand = c(0, 0)) +
    scale_y_continuous(breaks = brks_y, expand = c(0, 0)) +
    coord_fixed(xlim = res$xlim_km, ylim = res$ylim_km) +
    labs(
      title    = sprintf("%s — Anomalia %d (f − m)", res$name, res$year_ext),
      subtitle = sprintf("Ellissi r=%s | e^||v||=%.2f (%.1f°) | rho=%.0f km",
                         r_str, res$ratio_mean, res$ang_deg, res$rho_mean),
      x = "x (km)", y = "y (km)"
    ) +
    theme_clean()
}

grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow = 2, ncol = 2)))
for (i in seq_along(results_list)) {
  r_pos <- ((i - 1L) %/% 2L) + 1L
  c_pos <- ((i - 1L) %%  2L) + 1L
  print(make_aniso_map_plot(results_list[[i]]),
        vp = grid::viewport(layout.pos.row = r_pos, layout.pos.col = c_pos))
}

# ------------------------------------------------------------------------------
# 6. FIGURA 3: GRIGLIA 2x2 SEMIVARIOGRAMMI DIREZIONALI E DEI RESIDUI
# ------------------------------------------------------------------------------
make_vario_plot <- function(res) {
  v <- res$vario
  cols <- c("Est–Ovest" = "#1B6CA8", "Nord–Sud" = "#C0392B", "Residui" = "grey30")
  shps <- c("Est–Ovest" = 16,        "Nord–Sud" = 17,        "Residui" = 15)

  ggplot() +
    geom_hline(yintercept = v$sigma2_e, linetype = "dotted", color = "grey35", linewidth = 0.65) +
    geom_line(data = v$theo, aes(x = h_km, y = gamma, color = serie), linewidth = 0.85) +
    geom_point(data = v$emp, aes(x = h_km, y = gamma, color = serie, shape = serie), size = 1.9, alpha = 0.9) +
    scale_color_manual(values = cols, name = NULL) +
    scale_shape_manual(values = shps, name = NULL) +
    scale_x_continuous(limits = c(0, v$max_h), breaks = scales::pretty_breaks(n = 4)) +
    scale_y_continuous(limits = c(0, NA), breaks = scales::pretty_breaks(n = 4)) +
    labs(
      title    = res$name,
      subtitle = sprintf("SPDE (linee) vs empirico (punti) | σ_e² = %.4f", v$sigma2_e),
      x = "Distanza h (km)", y = expression(gamma(h) ~ " (°C"^2*")")
    ) +
    theme_clean() +
    theme(
      panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
      legend.key.width = unit(0.45, "cm"),
      legend.text      = element_text(size = 7.5)
    )
}

grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow = 2, ncol = 2)))
for (i in seq_along(results_list)) {
  r_pos <- ((i - 1L) %/% 2L) + 1L
  c_pos <- ((i - 1L) %%  2L) + 1L
  print(make_vario_plot(results_list[[i]]),
        vp = grid::viewport(layout.pos.row = r_pos, layout.pos.col = c_pos))
}
