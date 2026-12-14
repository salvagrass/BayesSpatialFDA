test_that("generate_toy_data produces correct dimensions and mathematical structures", {
  # 1. Setup a basic mesh using fmesher
  lattice <- fmesher::fm_lattice_2d(
    x = seq(0, 1, length.out = 5),
    y = seq(0, 1, length.out = 5)
  )
  test_mesh <- fmesher::fm_rcdt_2d_inla(lattice = lattice, extend = FALSE)

  N_vertices <- nrow(test_mesh$loc)
  M_years <- 10

  # 2. Generate toy data with a fixed seed
  toy_data <- generate_toy_data(
    mesh = test_mesh,
    num_year = M_years,
    mu_prior_mean = 15.0,
    sigma_e = 0.1,
    seed = 42
  )

  # 3. Test list structure and names
  expected_names <- c(
    "y_mat",
    "mu_true",
    "beta_mat",
    "Phi",
    "locs",
    "params"
  )
  expect_named(toy_data, expected_names, ignore.order = TRUE)

  # 4. Test dimensions and defaults
  expect_length(toy_data$mu_true, N_vertices)

  expect_equal(nrow(toy_data$y_mat), N_vertices)
  expect_equal(ncol(toy_data$y_mat), M_years)

  expect_equal(nrow(toy_data$beta_mat), N_vertices)
  expect_equal(ncol(toy_data$beta_mat), M_years)

  expect_equal(dim(toy_data$Phi), c(N_vertices, N_vertices))
  expect_null(toy_data$locs)

  expect_equal(toy_data$params$sigma_e, 0.1)
  expect_equal(toy_data$params$seed, 42)

  # 5. Test Mathematical Relationships
  expect_false(isTRUE(all.equal(toy_data$y_mat, toy_data$beta_mat)))

  # 6. Test Reproducibility
  toy_data_2 <- generate_toy_data(
    mesh = test_mesh,
    num_year = M_years,
    mu_prior_mean = 15.0,
    sigma_e = 0.1,
    seed = 42
  )

  expect_equal(toy_data$y_mat, toy_data_2$y_mat)
  expect_equal(toy_data$mu_true, toy_data_2$mu_true)
  expect_equal(toy_data$beta_mat, toy_data_2$beta_mat)
})

test_that("generate_toy_data handles custom observation locations (locs)", {
  lattice <- fmesher::fm_lattice_2d(
    x = seq(0, 1, length.out = 5),
    y = seq(0, 1, length.out = 5)
  )
  test_mesh <- fmesher::fm_rcdt_2d_inla(lattice = lattice, extend = FALSE)

  N_vertices <- nrow(test_mesh$loc)
  M_years <- 5
  custom_locs <- cbind(c(0.2, 0.5, 0.8), c(0.3, 0.5, 0.7))

  toy_data <- generate_toy_data(
    mesh = test_mesh,
    num_year = M_years,
    locs = custom_locs,
    seed = 42
  )

  expect_equal(dim(toy_data$y_mat), c(nrow(custom_locs), M_years))
  expect_equal(dim(toy_data$Phi), c(nrow(custom_locs), N_vertices))
  expect_equal(toy_data$locs, custom_locs)
})
