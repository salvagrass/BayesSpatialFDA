# Tests for validate_proposal(): defaults, cov normalization, haario/fixed
# dispatch, and the validation error paths. Pure R -- no C++ backend involved.

vprop <- function(proposal = list(), num_burn_in = 1000L)
  validate_proposal(proposal, num_burn_in = num_burn_in)

test_that("omitted proposal reproduces the old hardcoded Haario", {
  d <- vprop()
  expect_equal(d$type, "haario")
  expect_equal(d$warmup, 100L)
  expect_equal(d$cov, diag(0.01, 4))          # scalar default -> 0.01 * I_4
})

test_that("a scalar cov becomes scale * I and a matrix cov is kept", {
  expect_equal(vprop(list(cov = 0.5))$cov, diag(0.5, 4))

  m <- crossprod(matrix(rnorm(16), 4, 4)) + diag(4)   # SPD 4x4
  k <- vprop(list(type = "fixed", cov = m))
  expect_equal(k$type, "fixed")
  expect_equal(k$cov, matrix(as.numeric(m), 4, 4))    # kept, dimnames stripped
  expect_equal(k$warmup, 0L)                          # fixed sends warmup 0
})

test_that("fixed accepts only type + cov", {
  expect_equal(vprop(list(type = "fixed"))$cov, diag(0.01, 4))  # cov defaulted
  expect_error(vprop(list(type = "fixed", warmup = 10)), "unknown")
})

test_that("haario warmup is validated and defaults to 100", {
  expect_equal(vprop(list(type = "haario", warmup = 50L))$warmup, 50L)
  expect_error(vprop(list(warmup = -1)),      "non-negative integer")
  expect_error(vprop(list(warmup = 2.5)),     "non-negative integer")
  expect_error(vprop(list(warmup = c(1, 2))), "non-negative integer")
})

test_that("an EXPLICIT haario warmup must stay inside burn-in", {
  expect_error(vprop(list(warmup = 100L), num_burn_in = 100L), "less than num_burn_in")
  expect_error(vprop(list(warmup = 200L), num_burn_in = 100L), "less than num_burn_in")
  expect_silent(vprop(list(warmup = 99L),  num_burn_in = 100L))
})

test_that("the DEFAULT warmup is clamped to stay valid for short burn-in", {
  expect_equal(vprop(list(), num_burn_in = 1000L)$warmup, 100L)  # cap reached
  expect_equal(vprop(list(), num_burn_in = 80L)$warmup,   40L)   # half of burn-in
  expect_silent(vprop(list(), num_burn_in = 80L))                # never errors
})

test_that("an unknown proposal type is rejected", {
  expect_error(vprop(list(type = "mala")), "haario")
})

test_that("a bad covariance is rejected with a clear message", {
  expect_error(vprop(list(cov = -1)),                       "positive")   # scalar <= 0
  expect_error(vprop(list(cov = matrix(1, 2, 2))),          "4x4")        # wrong size
  expect_error(vprop(list(cov = matrix(c(1,2,3,4), 2, 2))), "4x4")
  ns <- matrix(1, 4, 4); ns[1, 2] <- 2                                    # non-symmetric
  expect_error(vprop(list(cov = ns)),                       "symmetric")
  expect_error(vprop(list(cov = diag(c(1, 1, 1, -1)))),     "positive definite")
})

test_that("proposal must be a (named) list", {
  expect_error(validate_proposal(42, num_burn_in = 100L), "list")
})
