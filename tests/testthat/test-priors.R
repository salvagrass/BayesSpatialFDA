# Tests for validate_priors(): defaults, normalization, EG/PC dispatch, and
# the validation error paths. Pure R -- no C++ backend involved.

vp <- function(priors = list(), V = 10L) validate_priors(priors, dims = list(V = V))

test_that("omitted priors reproduce the backend's old hardcoded defaults", {
  d <- vp(V = 5L)

  expect_equal(d$mu$mean, rep(15, 5))          # scalar broadcast over V vertices
  expect_equal(Matrix::diag(d$mu$prec), rep(1 / 1000, 5))  # scalar prec -> prec * I
  expect_equal(sum(abs(d$mu$prec)), sum(rep(1 / 1000, 5))) # purely diagonal

  expect_equal(d$sigma2$shape, 1)
  expect_equal(d$sigma2$rate, 0.1)

  expect_equal(d$theta$type, "eg")
  expect_equal(d$theta$lambda_kappa, 0.53)
  expect_equal(d$theta$lambda_sigma, 1.20)
  expect_equal(d$theta$prec_v, 1.13)
  expect_true(is.na(d$theta$lambda_v))         # EG does not use lambda_v
})

test_that("mu$mean broadcasts a scalar but keeps an explicit length-V vector", {
  expect_equal(vp(list(mu = list(mean = 3)), V = 4L)$mu$mean, rep(3, 4))

  v <- vp(list(mu = list(mean = c(1, 2, 3), prec = 4)), V = 3L)
  expect_equal(v$mu$mean, c(1, 2, 3))
  expect_equal(Matrix::diag(v$mu$prec), rep(4, 3))       # scalar prec -> prec * I
})

test_that("mu$prec accepts a scalar (prec * I) or a full V x V precision matrix", {
  # scalar: expanded to prec * I over the V vertices
  s <- vp(list(mu = list(prec = 2)), V = 3L)
  expect_s4_class(s$mu$prec, "dgCMatrix")
  expect_equal(as.matrix(s$mu$prec), diag(2, 3))

  # matrix: a symmetric V x V precision is kept (coerced to dgCMatrix)
  Q <- matrix(c(2, -1, 0, -1, 2, -1, 0, -1, 2), 3, 3)
  m <- vp(list(mu = list(prec = Q)), V = 3L)
  expect_s4_class(m$mu$prec, "dgCMatrix")
  expect_equal(as.matrix(m$mu$prec), Q)
})

test_that("components and fields merge over defaults independently", {
  p <- vp(list(sigma2 = list(shape = 2)))        # only shape given
  expect_equal(p$sigma2$shape, 2)                # overridden
  expect_equal(p$sigma2$rate, 0.1)               # still the default
  expect_equal(p$mu$mean, rep(15, 10))           # untouched component -> default
  expect_equal(p$theta$type, "eg")
})

test_that("EG parameters can be overridden", {
  e <- vp(list(theta = list(type = "eg", lambda_kappa = 2, prec_v = 5)))
  expect_equal(e$theta$lambda_kappa, 2)
  expect_equal(e$theta$prec_v, 5)
  expect_equal(e$theta$lambda_sigma, 1.20)       # not given -> EG default
  expect_true(is.na(e$theta$lambda_v))
})

test_that("PC prior takes its three parameters and leaves prec_v NA", {
  pc <- vp(list(theta = list(type = "pc",
                             lambda_kappa = 0.1, lambda_v = 0.2, lambda_sigma = 0.3)))
  expect_equal(pc$theta$type, "pc")
  expect_equal(pc$theta$lambda_kappa, 0.1)
  expect_equal(pc$theta$lambda_v, 0.2)
  expect_equal(pc$theta$lambda_sigma, 0.3)
  expect_true(is.na(pc$theta$prec_v))            # PC does not use prec_v
})

test_that("PC has no defaults: every parameter is required", {
  expect_error(
    vp(list(theta = list(type = "pc", lambda_kappa = 0.1, lambda_sigma = 0.3))),
    "requires"
  )
  expect_error(
    vp(list(theta = list(type = "pc"))),
    "lambda_kappa"
  )
})

test_that("an unknown theta type is rejected", {
  expect_error(vp(list(theta = list(type = "zzz"))), "eg")
})

test_that("non-positive or non-finite scalars are rejected", {
  expect_error(vp(list(mu = list(prec = -1))),           "positive")
  expect_error(vp(list(mu = list(prec = 0))),            "positive")
  expect_error(vp(list(sigma2 = list(shape = -2))),      "positive")
  expect_error(vp(list(sigma2 = list(rate = Inf))),      "positive")
  expect_error(vp(list(theta = list(lambda_kappa = 0))), "positive")
  expect_error(vp(list(theta = list(type = "pc", lambda_kappa = 1,
                                    lambda_v = -1, lambda_sigma = 1))), "positive")
})

test_that("a non-finite or mis-sized mu mean is rejected", {
  expect_error(vp(list(mu = list(mean = c(1, NA, 3))), V = 3L), "finite")
  expect_error(vp(list(mu = list(mean = c(1, 2))),     V = 5L), "length")
})

test_that("a mis-sized, non-symmetric, or non-finite mu precision matrix is rejected", {
  expect_error(vp(list(mu = list(prec = diag(4))), V = 3L), "matrix")   # wrong dims
  nonsym <- matrix(c(1, 2, 0, 0, 1, 0, 0, 0, 1), 3, 3)
  expect_error(vp(list(mu = list(prec = nonsym)), V = 3L), "symmetric")
  bad <- diag(3); bad[1, 1] <- Inf
  expect_error(vp(list(mu = list(prec = bad)), V = 3L), "finite")
})

test_that("unknown components and fields are caught, not silently ignored", {
  expect_error(vp(list(bogus = 1)),                       "unknown")
  expect_error(vp(list(mu = list(meen = 1))),             "unknown")   # typo'd 'mean'
  expect_error(vp(list(sigma2 = list(scale = 1))),        "unknown")
  expect_error(vp(list(theta = list(precv = 1))),         "unknown")   # typo'd 'prec_v'
})

test_that("priors must be a (named) list", {
  expect_error(validate_priors(42, dims = list(V = 3L)), "list")
})
