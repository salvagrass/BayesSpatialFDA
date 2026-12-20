# validate_priors(): normalize the user's `priors` list into the C++-facing
# prior spec (one sub-list per prior).
#
# Three priors feed the sampler:
#   mu      prior on the GP mean: a mean and a precision (a scalar used as
#           prec * I, or a V x V symmetric matrix), shared by the centered and
#           ASIS updates (MuCenteredStep / AsisStep).
#   sigma2  inverse-gamma prior on the error variance (Sigma2Step): shape, rate.
#   theta   prior on the SPDE hyperparameters (kappa, sigma_beta, v1, v2),
#           either penalized-complexity (PCPrior) or exponential/Gaussian
#           (EGPrior). Both use lambda_kappa and lambda_sigma; the anisotropy
#           term differs (PC: rate lambda_v; EG: Gaussian precision prec_v), so
#           parameters are named and validated per type, never positional.
#
# EG supplies defaults for any omitted field. PC has none, so type = "pc"
# requires lambda_kappa, lambda_v and lambda_sigma to be given explicitly.
#
# `%||%` is defined in validate_record.R and shared across the package.

# Defaults used for any omitted component or field.
.default_priors <- function() list(
  mu     = list(mean = 15, prec = 1/1000),
  sigma2 = list(shape = 1, rate = 0.1),
  theta  = list(type = "eg", lambda_kappa = 0.53, lambda_sigma = 1.20,
                prec_v = 1.13)
)

# Small validators
.pos_scalar <- function(x, what) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) || x <= 0)
    stop("`", what, "` must be a single positive finite number.", call. = FALSE)
  as.numeric(x)
}

# Reject misspelled / unexpected fields rather than silently ignoring them
# (a typo like `precv` would otherwise fall back to a default without warning).
.check_names <- function(x, allowed, what) {
  unknown <- setdiff(names(x), allowed)
  if (length(unknown))
    stop("unknown field(s) in `", what, "`: ", paste(unknown, collapse = ", "),
         "; valid: ", paste(allowed, collapse = ", "), ".", call. = FALSE)
  invisible(x)
}

# Component validators
.validate_mu <- function(mu, V) {
  .check_names(mu, c("mean", "prec"), "priors$mu")
  d    <- .default_priors()$mu

  mean <- mu$mean %||% d$mean
  if (!is.numeric(mean) || !all(is.finite(mean)))
    stop("`priors$mu$mean` must be numeric and finite.", call. = FALSE)
  if (length(mean) == 1L)
    mean <- rep(mean, V)                 # broadcast a scalar over the V vertices
  else if (length(mean) != V)
    stop("`priors$mu$mean` must have length 1 or V = ", V, ", got ",
         length(mean), ".", call. = FALSE)

  prec <- mu$prec %||% d$prec
  if (is.matrix(prec) || inherits(prec, "Matrix")) {
    if (is.matrix(prec) && !is.numeric(prec))
      stop("`priors$mu$prec` must be numeric.", call. = FALSE)
    if (nrow(prec) != V || ncol(prec) != V)
      stop("`priors$mu$prec` must be a ", V, " x ", V, " matrix, got ",
           nrow(prec), " x ", ncol(prec), ".", call. = FALSE)
    # Coerce to dgCMatrix (both triangles populated) for RcppEigen.
    # Order matters: CsparseMatrix before generalMatrix avoids densifying ddiMatrix.
    prec <- as(as(as(prec, "dMatrix"), "CsparseMatrix"), "generalMatrix")
    prec <- Matrix::drop0(prec)
    if (!all(is.finite(prec@x)))
      stop("`priors$mu$prec` must contain only finite values.", call. = FALSE)
    if (!isTRUE(Matrix::isSymmetric(prec, tol = 1e-10)))
      stop("`priors$mu$prec` must be symmetric.", call. = FALSE)
  } else {
    val  <- .pos_scalar(prec, "priors$mu$prec")
    prec <- Matrix::sparseMatrix(
      i = seq_len(V),
      j = seq_len(V),
      x = rep(val, V),
      dims = c(V, V)
    )
  }

  list(mean = as.numeric(mean), prec = prec)
}

.validate_sigma2 <- function(s) {
  .check_names(s, c("shape", "rate"), "priors$sigma2")
  d <- .default_priors()$sigma2
  list(shape = .pos_scalar(s$shape %||% d$shape, "priors$sigma2$shape"),
       rate  = .pos_scalar(s$rate  %||% d$rate,  "priors$sigma2$rate"))
}

.validate_theta <- function(th) {
  .check_names(th, c("type", "lambda_kappa", "lambda_sigma", "lambda_v",
                     "prec_v"), "priors$theta")
  d    <- .default_priors()$theta
  type <- th$type %||% d$type
  if (!is.character(type) || length(type) != 1L || !type %in% c("eg", "pc"))
    stop('`priors$theta$type` must be "eg" or "pc".', call. = FALSE)

  if (type == "eg") {
    # EG: fill any omitted parameter from the defaults.
    list(type         = "eg",
         lambda_kappa = .pos_scalar(th$lambda_kappa %||% d$lambda_kappa,
                                    "priors$theta$lambda_kappa"),
         lambda_sigma = .pos_scalar(th$lambda_sigma %||% d$lambda_sigma,
                                    "priors$theta$lambda_sigma"),
         prec_v       = .pos_scalar(th$prec_v %||% d$prec_v,
                                    "priors$theta$prec_v"),
         lambda_v     = NA_real_)          # unused by EG
  } else {
    # PC: no defaults; every parameter must be given.
    req  <- c("lambda_kappa", "lambda_v", "lambda_sigma")
    miss <- req[vapply(req, function(k) is.null(th[[k]]), logical(1))]
    if (length(miss))
      stop('`priors$theta$type = "pc"` requires ', paste(req, collapse = ", "),
           " (missing: ", paste(miss, collapse = ", "), ").", call. = FALSE)
    list(type         = "pc",
         lambda_kappa = .pos_scalar(th$lambda_kappa, "priors$theta$lambda_kappa"),
         lambda_v     = .pos_scalar(th$lambda_v,     "priors$theta$lambda_v"),
         lambda_sigma = .pos_scalar(th$lambda_sigma, "priors$theta$lambda_sigma"),
         prec_v       = NA_real_)          # unused by PC
  }
}

# Public: validate and normalize the whole `priors` list.
# priors : named list with optional components mu / sigma2 / theta.
# dims   : list(V = n_vertices), used to broadcast and check the mu mean length.
# returns: list(mu = list(mean[V], prec[V,V]), sigma2 = list(shape, rate),
#               theta = list(type, lambda_kappa, lambda_sigma, lambda_v, prec_v)),
#          where the anisotropy field not used by `type` is NA.
validate_priors <- function(priors = list(), dims) {
  if (is.null(priors)) priors <- list()
  if (!is.list(priors))
    stop("`priors` must be a (possibly empty) named list.", call. = FALSE)
  .check_names(priors, c("mu", "sigma2", "theta"), "priors")

  list(
    mu     = .validate_mu(priors$mu %||% list(), dims$V),
    sigma2 = .validate_sigma2(priors$sigma2 %||% list()),
    theta  = .validate_theta(priors$theta %||% list())
  )
}
