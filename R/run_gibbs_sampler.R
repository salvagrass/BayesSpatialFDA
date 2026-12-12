#' Run the SPDE Gibbs Sampler
#'
#' User-facing entry point for the Bayesian spatial functional model. It
#' validates the inputs, lowers the friendly `record` specification into the
#' normalized spec the C++ backend consumes (see [validate_record()]), and
#' calls the compiled multi-chain Gibbs sampler.
#'
#' The problem dimensions are derived from the inputs, so they never have to be
#' passed by hand: `V` (number of mesh vertices / basis functions) is
#' `ncol(Phi)` and `T` (number of years) is `ncol(Y)`.
#'
#' @param Phi Sparse observation matrix, `N x V` (one row per observation).
#' @param Y Numeric observation matrix, `N x T`.
#' @param Gx,Gy,Gxy Sparse SPDE stiffness matrices, each `V x V`.
#' @param C Numeric vector of length `V` (the lumped mass / `diag(C)`).
#' @param num_iters Total number of Gibbs sweeps (burn-in included).
#' @param num_burn_in Number of initial sweeps treated as burn-in.
#' @param record What to record, as a character vector or list of record
#'   expressions; see [validate_record()] for the grammar (e.g. `"theta"`,
#'   `"beta[,2]"`, `"mean(beta)"`, or `list(target = "mu", thin = 10)`). The
#'   default keeps cheap traces for the small parameters and online mean/sd
#'   summaries for the high-dimensional fields.
#' @param thin Default thinning applied to every record entry that does not
#'   override it via the list form.
#'
#' @return A named list with one element per chain (`chain1`, `chain2`, ...).
#'   Each chain is a list keyed by the record output names: a scalar trace is a
#'   numeric vector, a vector trace a list of vectors, a matrix trace a list of
#'   matrices, and a `mean()`/`sd()` summary a single matrix.
#' @export
run_gibbs_sampler <- function(Phi, Y, Gx, Gy, Gxy, C,
                              num_iters, num_burn_in,
                              record = c("theta", "sigma2", "accept",
                                         "mean(beta)", "sd(beta)",
                                         "mean(mu)", "sd(mu)"),
                              thin = 1L) {

  # --- coerce to the types the C++ backend expects -------------------------
  Phi <- methods::as(Phi, "dgCMatrix")
  Gx  <- methods::as(Gx,  "dgCMatrix")
  Gy  <- methods::as(Gy,  "dgCMatrix")
  Gxy <- methods::as(Gxy, "dgCMatrix")
  Y   <- as.matrix(Y)
  C   <- as.numeric(C)

  # --- dimensions, derived from the inputs ---------------------------------
  N <- nrow(Y)     # observations
  Tn <- ncol(Y)    # years / time points
  V <- ncol(Phi)   # mesh vertices (basis functions)

  # --- consistency checks: fail in R, before anything reaches C++ ----------
  if (nrow(Phi) != N)
    stop("Phi has ", nrow(Phi), " rows but Y has ", N,
         " (need one Phi row per observation).", call. = FALSE)
  for (nm in c("Gx", "Gy", "Gxy")) {
    G <- get(nm)
    if (nrow(G) != V || ncol(G) != V)
      stop(nm, " must be V x V (V = ", V, "), got ",
           nrow(G), " x ", ncol(G), ".", call. = FALSE)
  }
  if (length(C) != V)
    stop("C must have length V = ", V, ", got ", length(C), ".", call. = FALSE)

  num_iters   <- as.integer(num_iters)
  num_burn_in <- as.integer(num_burn_in)
  if (length(num_iters) != 1L || is.na(num_iters) || num_iters <= 0L)
    stop("num_iters must be a single positive integer.", call. = FALSE)
  if (length(num_burn_in) != 1L || is.na(num_burn_in) ||
      num_burn_in < 0L || num_burn_in >= num_iters)
    stop("num_burn_in must be a single integer in [0, num_iters).", call. = FALSE)

  # --- validate + translate the record into the normalized spec ------------
  spec <- validate_record(record, thin = thin, dims = list(V = V, T = Tn))

  # --- call the compiled multi-chain sampler -------------------------------
  chains <- .run_gibbs_sampler_cpp(
    Phi, Y, Gx, Gy, Gxy, C, num_iters, num_burn_in, spec
  )

  names(chains) <- paste0("chain", seq_along(chains))
  chains
}
