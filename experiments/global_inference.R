library(tibble)
library(dplyr)
library(tidyr)
library(coda)
library(ggplot2)
library(maps)
devtools::load_all()


## CLEANING UP THE DATA
data_path <- "data/climate_data.RData"
load(data_path)
data_tibble <- as_tibble(data)
cat(sprintf(
  "Climate data loaded from '%s' (%d rows, %d columns)\n",
  data_path,
  nrow(data_tibble),
  ncol(data_tibble)
))
print(head(data_tibble, 3))


# Selecting just the columns of interest
data_tibble <- data_tibble %>%
  select(latitude, longitude, year, temp_tot) 

cat(sprintf(
  "\nNumber of measurements: %d | Years : %d-%d | Lat: [%d, %d] | Lon: [%d, %d]\n",
  nrow(data_tibble),
  min(data_tibble$year),
  max(data_tibble$year),
  min(data_tibble$latitude),
  max(data_tibble$latitude),
  min(data_tibble$longitude),
  max(data_tibble$longitude)
))

# Getting rid of the singular points at the poles
poles_df <- data_tibble %>%
  filter(latitude == -90 | latitude == 90) %>%
  group_by(latitude, year) %>%
  summarise(temp_tot = mean(temp_tot, na.rm = TRUE), .groups = "drop") %>%
  mutate(longitude = 0L)

not_poles_df <- data_tibble %>%
  filter(latitude != -90 & latitude != 90)

if (any(not_poles_df$longitude == -180) && any(not_poles_df$longitude == 180)) {
  not_poles_df <- not_poles_df %>% filter(longitude < 180)
  cat("Removed duplicate meridian with value == 180.\n")
}

data_tibble_cleaned <- bind_rows(not_poles_df, poles_df)

# Checking for uniqueness
if (any(duplicated(data_tibble_cleaned[, c("latitude", "longitude", "year")]))) {
  stop("Duplicate entries found in the cleaned data.")
} else {
  cat("No duplicate entries found in the cleaned data.\n")
}

data_tibble_cleaned <- data_tibble_cleaned %>%
  arrange(latitude,longitude,year)

# Reshape the data into a matrix format with years as columns
data_matrix <- data_tibble_cleaned %>%
  pivot_wider(names_from = year, values_from = temp_tot) %>%
  arrange(latitude, longitude) %>%
  select(-latitude, -longitude) %>%
  as.matrix()

# Computing the 3d coordinates for inference on the sphere
coords_df <- data_tibble_cleaned %>%
  distinct(latitude, longitude) %>%
  arrange(latitude, longitude) %>%
  mutate(
    lat_rad = latitude * pi / 180,
    lon_rad = longitude * pi / 180,
    is_pole = abs(latitude) == 90,
    x = ifelse(is_pole, 0, cos(lat_rad) * cos(lon_rad)),
    y = ifelse(is_pole, 0, cos(lat_rad) * sin(lon_rad)),
    z = ifelse(is_pole, sign(latitude), sin(lat_rad))
  )

loc_matrix <- coords_df %>%
  select(x, y, z) %>%
  as.matrix()


# Maybe we could apply area thinning to treat the smaller areas near the poles

## SPDE MESH CONSTRUCTION
globes_ref <- 16L

mesh <- fm_rcdt_2d_inla(globe = globes_ref)

N <- nrow(data_matrix)
M <- ncol(data_matrix)
V <- mesh$n

cat("Nr. of vertices (V):",V,"| Years (M):",M,"| Observations (N):",N,"\n")

Phi <- as(fm_basis(mesh,loc=loc_matrix), "dgCMatrix")
matrices <- build_spde_matrices(mesh, manifold = "spherical")
Gx <- as(matrices$K11, "dgCMatrix")
Gy <- as(matrices$K22, "dgCMatrix")
Gxy <- as(matrices$K12, "dgCMatrix")
C_vec <- as.numeric(Matrix::diag(matrices$C))

## RUNNING GIBBS SAMPLER
num_iterations <- 10000L
num_burn_in <- 2000L
num_chains <- 3L
parallel <- list(chain_threads = 3L, chol_threads = 5L)

Q_mu_prior <- build_precision_matrix(
  spde_matrices = matrices,
  kappa = 1.5,
  sigma_beta = 30,
  v1 = 0.7,
  v2 = 0.0
)
priors <- list(
  mu = list(mean = 15, prec = Q_mu_prior),
  sigma2 = list(shape = 1, rate = 0.1),
  theta = list(type = "eg", lambda_kappa = 0.53, lambda_sigma = 1.20,
               prec_v = 1.13)
)

record_full <- list(
  "theta",
  "sigma2",
  list(target = "mu", thin = 15L),
  list(target = "beta", thin = 15L),
  "mean(beta)",
  "sd(beta)",
  "mean(mu)",
  "sd(mu)"
)

cat("\n[R] Starting C++ Gibbs Engine (Sphere)...\n")
t_start <- proc.time()

fit <- run_gibbs_sampler(
  Phi,data_matrix,Gx,Gy,Gxy,C_vec,
  num_iters = num_iterations,
  num_burn_in = num_burn_in,
  num_chains = num_chains,
  record = record_full,
  priors = priors,
  parallel = parallel,
  proposal = list(type = "haario", cov = 0.01, warmup = 500L)
)

elapsed <- (proc.time() - t_start)[["elapsed"]]
cat(sprintf("\n[R] C++ Sampler Finished in %.2f s\n", elapsed))


## DIAGNOSTICS AND SUMMARY

# Creating the mcmc.list objects for sigma2 and theta
sigma_eps_mcmc <- mcmc.list(lapply(fit, function(ch) {
  mcmc(ch$sigma2, start = num_burn_in + 1L)
}))

theta_mcmc <- mcmc.list(lapply(fit, function(ch) {
  mat <- do.call(rbind, ch$theta)
  colnames(mat) <- c("kappa", "sigma_beta", "v1", "v2")
  mcmc(mat, start = num_burn_in + 1L)
}))

se_arr <- as.matrix(sigma_eps_mcmc)
th_arr <- as.matrix(theta_mcmc)

derived_mat <- cbind(
  sigma_epsilon_C = sqrt(as.numeric(se_arr)),
  range_rad = sqrt(8) / th_arr[, "kappa"],
  range_km = (sqrt(8) / th_arr[, "kappa"]) * 6371,
  aniso_ratio_a = exp(sqrt(th_arr[, "v1"]^2 + th_arr[, "v2"]^2)),
  aniso_angle_deg = 0.5 * atan2(th_arr[, "v2"], th_arr[, "v1"]) * 180 / pi
)

all_params <- cbind(
  sigma2_epsilon = as.numeric(se_arr),
  th_arr,
  derived_mat
)

summary_table <- data.frame(
  Parameter = colnames(all_params),
  Mean = unname(colMeans(all_params)),
  SD = unname(apply(all_params, 2, sd)),
  CI_2.5 = unname(apply(all_params, 2, quantile, probs = 0.025)),
  Median = unname(apply(all_params, 2, median)),
  CI_97.5 = unname(apply(all_params, 2, quantile, probs = 0.975)),
  row.names = NULL
)

print(summary_table)


## Gelman-Rubin R-hat diagnostic
all_hyper_mcmc <- mcmc.list(lapply(seq_along(fit), function(i) {
  mat <- cbind(
    sigma2_epsilon = as.numeric(sigma_eps_mcmc[[i]]),
    as.matrix(theta_mcmc[[i]])
  )
  mcmc(mat, start = num_burn_in + 1L)
}))

cat("--- Gelman-Rubin R-hat ---\n")
print(round(gelman.diag(all_hyper_mcmc,autoburnin=FALSE)$psrf, 4))

## ESS & ESS / second (summed across chains)
ess_total <- coda::effectiveSize(all_hyper_mcmc)
ess_per_sec <- ess_total / elapsed

ess_summary <- data.frame(
  Parameter = names(ess_total),
  ESS_Total = round(as.numeric(ess_total), 1),
  ESS_per_Sec = round(as.numeric(ess_per_sec), 2),
  row.names = NULL
)

cat("\n--- Efficiency (ESS / second) ---\n")
print(ess_summary, row.names = FALSE)
cat(sprintf(
  "Min ESS/s: %.2f | Mean ESS/s: %.2f\n",
  min(ess_per_sec), mean(ess_per_sec)
))


## Traceplots 
param_names <- c("kappa", "sigma_beta", "v1", "v2")
par(mfrow = c(5, 2), mar = c(2.5, 4, 2.5, 1))

traceplot(sigma_eps_mcmc, main = expression("Traceplot - " * sigma[epsilon]^2))
densplot(sigma_eps_mcmc, main = expression("Density - " * sigma[epsilon]^2))

for (i in seq_along(param_names)) {
  traceplot(
    theta_mcmc[, i, drop = FALSE],
    main = paste("Traceplot -", param_names[i])
  )
  densplot(
    theta_mcmc[, i, drop = FALSE],
    main = paste("Density -", param_names[i])
  )
}
par(mfrow = c(1, 1))

## Autocorrelation plot
coda::autocorr.plot(all_hyper_mcmc[[1]], lag.max = 50, ask = FALSE)

## Plotting maps 

# Computing the total mean and the total standard deviation of mu(s) across all chains and iterations
M <- do.call(cbind,lapply(fit,function(chain) as.numeric(chain$mu_mean)))
S <- do.call(cbind,lapply(fit,function(chain) as.numeric(chain$mu_sd)))

K <- ncol(M)
num_saved <- num_iterations - num_burn_in

mu_mean <- rowMeans(M)
ss_within <- rowSums((num_saved - 1) * S^2)
ss_between <- rowSums(num_saved * (M - mu_mean)^2)
mu_sd <- sqrt((ss_within + ss_between) / (K * num_saved- 1))

# Posterior climatological mean mu(s)
p_mu <- plot_spde_field_sphere(
  mesh = mesh,
  field_vector = mu_mean,
  main_title = expression("Posterior Climatological Mean " * mu(s) * " (1983-2007)"),
  palette = "Inferno",
  rev_palette = FALSE,
  zlim = c(-55, 35),
  legend_title = expression(degree * "C")
)

print(p_mu)

p_sd <- plot_spde_field_sphere(
  mesh = mesh,
  field_vector = mu_sd,
  main_title = expression("Posterior Uncertainty SD(" * mu(s) * " | Y)"),
  palette = "Viridis",
  rev_palette = FALSE,
  legend_title = expression(degree * "C")
)

print(p_sd)

## Plotting Temporal Warming Trend (1983-2007)

# Weight vector for averaging the vertices
weight_vec <- C_vec / sum(C_vec)

# Extracting the beta coefficient for all the draws across all chains and iterations
beta_samples <- do.call(c,lapply(fit, function(chain) {
  chain$beta
}))


anom_list <- lapply(beta_samples,function(beta_mat){
  T_bar <- as.numeric(crossprod(weight_vec, beta_mat))
  T_bar - mean(T_bar)
})


anom_mat <- do.call(rbind, anom_list)

years <- as.integer(colnames(data_matrix))
ts_df <- data.frame(
  year = years,
  mean = colMeans(anom_mat),
  low  = apply(anom_mat, 2, quantile, probs = 0.025),
  high = apply(anom_mat, 2, quantile, probs = 0.975)
)

t_c <- years - mean(years)
trend_draws <- as.numeric(anom_mat %*% t_c) / sum(t_c^2) * 10
trend_mean  <- mean(trend_draws)
trend_ci    <- quantile(trend_draws, probs = c(0.025, 0.975))

ts_df$trend_line <- (trend_mean / 10) * t_c

p_warming <- ggplot2::ggplot(ts_df, ggplot2::aes(x = year, y = mean)) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  ggplot2::geom_ribbon(
    ggplot2::aes(ymin = low, ymax = high),
    fill = "firebrick3",
    alpha = 0.25
  ) +
  ggplot2::geom_line(color = "firebrick3", linewidth = 0.8) +
  ggplot2::geom_point(color = "firebrick3", size = 1.8) +
  ggplot2::geom_line(
    ggplot2::aes(y = trend_line),
    color = "grey20",
    linetype = "dotted",
    linewidth = 0.8
  ) +
  ggplot2::labs(
    title = "Area-Weighted Global Temperature Anomaly (1983-2007)",
    subtitle = sprintf(
      "Posterior linear trend: %+.2f deg C/decade (95%% CI: [%+.2f, %+.2f])",
      trend_mean, trend_ci[1], trend_ci[2]
    ),
    x = "Year",
    y = expression("Global Anomaly vs. 1983-2007 Mean (" * degree * "C)")
  ) +
  ggplot2::theme_minimal(base_size = 12)

print(p_warming)


## Plotting Spatial Warimg Trend (1983-2007)
t_c  <- years - mean(years)
t_ss <- sum(t_c^2)

vertex_trends <- lapply(beta_samples, function(beta_mat) {
  10 * as.numeric(beta_mat %*% t_c) / t_ss
})

trend_mat <- do.call(rbind,vertex_trends) ## num_draws x V matrix

trend_mean <- colMeans(trend_mat)
trend_sd   <- apply(trend_mat, 2, sd)
trend_pos_prob <- colMeans(trend_mat > 0.3)  ## Probability of warming trend > 0.3 deg C/decade

p_trend_mean <- plot_spde_field_sphere(
  mesh = mesh,
  field_vector = trend_mean,
  main_title = expression("Posterior Warming Trend " * gamma(s) * " (1983-2007)"),
  palette = "RdBu",
  rev_palette = TRUE,
  symmetric = TRUE,
  zlim = c(-1, 1),
  legend_title = expression(degree * "C / dec")
)

p_trend_sd <- plot_spde_field_sphere(
  mesh = mesh,
  field_vector = trend_sd,
  main_title = expression("Posterior Uncertainty SD(" * gamma(s) * " | Y)"),
  palette = "Viridis",
  rev_palette = FALSE,
  legend_title = expression(degree * "C / dec")
)

p_trend_prob <- plot_spde_field_sphere(
   mesh = mesh,
   field_vector = trend_pos_prob,
   main_title = expression("Warming Hotspots: P(" * gamma(s) > 0.3 * " " * degree * "C/dec | Y)"),
  palette = c("#f7f7f7", "#fee8c8", "#fdbb84", "#e34a33", "#990000"),
  rev_palette = FALSE,
  zlim = c(0, 1),
  legend_title = "Prob.",
  coast_color = "grey25",
  coast_lwd = 0.35
)

print(p_trend_mean)
print(p_trend_sd)
print(p_trend_prob)

## Saving the results 

dir.create("results", showWarnings = FALSE)

saveRDS(
  list(
    fit = fit,
    mesh = mesh,
    spde_matrices = matrices,
    summary_table = summary_table,
    years = as.integer(colnames(data_matrix))
  ), 
  file = "results/gibbs_fit.rds")x