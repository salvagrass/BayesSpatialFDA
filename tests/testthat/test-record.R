dims <- list(V = 100L, T = 20L)

one <- function(x, thin = 1L) validate_record(x, thin = thin, dims = dims)[[1]]

test_that("whole objects map to the right field, shape and reducer", {
  b <- one("beta")
  expect_equal(b$field, "spatial_coeffs")
  expect_equal(b$shape, "matrix")
  expect_equal(b$reducer, "none")
  expect_equal(b$name, "beta")
  expect_length(b$rows, 0)
  expect_length(b$cols, 0)

  expect_equal(one("mu")$shape, "vector")
  expect_equal(one("theta")$field, "spde_hyperparameters")
  expect_equal(one("theta")$shape, "vector")
  expect_equal(one("sigma2")$field, "error_variance")
  expect_equal(one("sigma2")$shape, "scalar")
  expect_equal(one("accept")$field, "new_theta")
  expect_equal(one("accept")$shape, "scalar")
})

test_that("reducers are peeled off without changing the spatial shape", {
  m <- one("mean(beta)")
  expect_equal(m$reducer, "mean")
  expect_equal(m$shape, "matrix")      # reduces over draws, not over space
  expect_equal(m$name, "beta_mean")

  s <- one("sd(mu)")
  expect_equal(s$reducer, "sd")
  expect_equal(s$shape, "vector")
  expect_equal(s$name, "mu_sd")
})

test_that("column / row slices of a matrix collapse one dimension to a vector", {
  col <- one("beta[,2]")
  expect_equal(col$shape, "vector")
  expect_length(col$rows, 0)           # all rows
  expect_equal(col$cols, 1L)           # 0-based
  expect_equal(col$name, "beta_c2")

  row <- one("beta[1,]")
  expect_equal(row$shape, "vector")
  expect_equal(row$rows, 0L)
  expect_length(row$cols, 0)
  expect_equal(row$name, "beta_r1")
})

test_that("single elements collapse to scalars", {
  el <- one("beta[1,2]")
  expect_equal(el$shape, "scalar")
  expect_equal(el$rows, 0L)
  expect_equal(el$cols, 1L)
  expect_equal(el$name, "beta_r1_c2")

  mu4 <- one("mu[4]")
  expect_equal(mu4$shape, "scalar")
  expect_equal(mu4$rows, 3L)           # vector selection lives in rows
  expect_length(mu4$cols, 0)
  expect_equal(mu4$name, "mu_4")
})

test_that("vector index expressions (c(), :) are evaluated and stay vectors", {
  sub <- one("mu[c(1,4,7)]")
  expect_equal(sub$shape, "vector")
  expect_equal(sub$rows, c(0L, 3L, 6L))
  expect_equal(sub$name, "mu_1-4-7")

  rng <- one("theta[1:2]")
  expect_equal(rng$shape, "vector")
  expect_equal(rng$rows, c(0L, 1L))
})

test_that("indices are converted from 1-based (R) to 0-based (C++)", {
  expect_equal(one("mu[1]")$rows, 0L)
  expect_equal(one("beta[1,1]")$rows, 0L)
  expect_equal(one("beta[1,1]")$cols, 0L)
})

test_that("mixing summaries and traces of the same parameter is allowed", {
  specs <- validate_record(c("mean(beta)", "beta[1,]"), thin = 1L, dims = dims)
  expect_length(specs, 2)
  expect_equal(vapply(specs, `[[`, "", "name"), c("beta_mean", "beta_r1"))
  expect_equal(specs[[1]]$reducer, "mean")
  expect_equal(specs[[2]]$reducer, "none")
})

test_that("thin is carried through and overridable per entry via the list form", {
  expect_equal(one("beta", thin = 5L)$thin, 5L)

  specs <- validate_record(
    list("theta", list(target = "beta[,2]", thin = 10L, name = "my_col")),
    thin = 1L, dims = dims
  )
  expect_equal(specs[[1]]$thin, 1L)
  expect_equal(specs[[2]]$thin, 10L)
  expect_equal(specs[[2]]$name, "my_col")   # user name overrides the auto one
})

test_that("burnin defaults come from the target registry", {
  # posterior parameters drop burn-in; the acceptance flag keeps it
  expect_false(one("theta")$burnin)
  expect_false(one("mu")$burnin)
  expect_false(one("sigma2")$burnin)
  expect_false(one("mean(beta)")$burnin)   # reducer doesn't affect burnin
  expect_true(one("accept")$burnin)
})

test_that("burnin is overridable per entry via the list form", {
  specs <- validate_record(
    list(list(target = "theta",  burnin = TRUE),    # keep burn-in on a param
         list(target = "accept", burnin = FALSE)),  # drop it on accept
    thin = 1L, dims = dims
  )
  expect_true(specs[[1]]$burnin)
  expect_false(specs[[2]]$burnin)
})

test_that("non-logical burnin is rejected", {
  expect_error(
    validate_record(list(list(target = "theta", burnin = "yes")),
                    thin = 1L, dims = dims),
    "must be a single TRUE/FALSE"
  )
  expect_error(
    validate_record(list(list(target = "theta", burnin = c(TRUE, FALSE))),
                    thin = 1L, dims = dims),
    "must be a single TRUE/FALSE"
  )
})

test_that("default record expands to the expected spec names", {
  default <- c("theta", "sigma2", "accept",
               "mean(beta)", "sd(beta)", "mean(mu)", "sd(mu)")
  specs <- validate_record(default, thin = 1L, dims = dims)
  expect_equal(
    vapply(specs, `[[`, "", "name"),
    c("theta", "sigma2", "accept", "beta_mean", "beta_sd", "mu_mean", "mu_sd")
  )
})

# ---- errors, all raised in R before anything reaches C++ ------------

test_that("unknown targets are rejected", {
  expect_error(one("gamma"), "unknown record target")
  expect_error(one("b[1,]"), "unknown record target")   # alias is 'beta', not 'b'
})

test_that("out-of-range indices are rejected against dims", {
  expect_error(one("mu[0]"),      "out of range")
  expect_error(one("mu[101]"),    "out of range")
  expect_error(one("beta[1,99]"), "out of range")
  expect_error(one("theta[5]"),   "out of range")       # theta has length 4
})

test_that("wrong number of index dimensions is rejected", {
  expect_error(one("mu[1,2]"),  "expects 1 index")
  expect_error(one("beta[2]"),  "expects 2 index")
  expect_error(one("sigma2[1]"),"expects 0 index")
})

test_that("non-integer and unsupported reducers / expressions are rejected", {
  expect_error(one("mu[1.5]"),       "whole numbers")
  expect_error(one("var(beta)"),     "unsupported record expression")
  expect_error(one("mean(sd(beta))"),"unsupported record expression")
})

test_that("duplicate output names are rejected", {
  expect_error(
    validate_record(c("beta[,1]", "beta[,1]"), thin = 1L, dims = dims),
    "duplicate record names"
  )
})
