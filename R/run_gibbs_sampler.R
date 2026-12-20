#' Run the SPDE Gibbs Sampler
#'
#' User-facing entry point for the Bayesian spatial functional model. It
#' validates the inputs, lowers the friendly `record` specification into the
#' normalized spec the C++ backend consumes (see `validate_record()`), and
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
#' @param num_chains Number of independent chains to run (default 3). A
#'   statistical choice: more chains sharpen the convergence diagnostics
#'   (R-hat), and each chain is seeded independently from `parallel$seed`. How
#'   many of them run at the same time is `parallel$chain_threads`.
#' @param record What to record, as a character vector or list of record
#'   expressions; see `validate_record()` for the grammar (e.g. `"theta"`,
#'   `"beta[,2]"`, `"mean(beta)"`, or `list(target = "mu", thin = 10)`). The
#'   default keeps cheap traces for the small parameters and online mean/sd
#'   summaries for the high-dimensional fields.
#' @param thin Default thinning applied to every record entry that does not
#'   override it via the list form.
#' @param priors Optional named list of model priors; any omitted component or
#'   field falls back to a tuned default. Components: `mu = list(mean, prec)`
#'   (GP-mean prior, `mean` a scalar broadcast over the `V` vertices or a
#'   length-`V` vector, `prec` a positive scalar used as `prec * I` or a
#'   `V` x `V` symmetric precision matrix); `sigma2 = list(shape, rate)`
#'   (inverse-gamma error
#'   variance); and `theta = list(type, ...)` for the SPDE hyperparameters, with
#'   `type = "eg"` (default; `lambda_kappa`, `lambda_sigma`, `prec_v`) or `"pc"`
#'   (`lambda_kappa`, `lambda_v`, `lambda_sigma`). See `validate_priors()`.
#' @param proposal Optional named list choosing the Metropolis-Hastings proposal
#'   for the SPDE hyperparameters. `type` is `"haario"` (adaptive, default) or
#'   `"fixed"`. Both take `cov`, a positive scalar (used as `cov * I`) or a 4x4
#'   positive-definite matrix; `"haario"` also takes `warmup`, the number of
#'   initial sweeps run with a fixed proposal before adaptation (below
#'   `num_burn_in`). See `validate_proposal()`.
#' @param parallel Optional named list for parallel execution and
#'   reproducibility. Parallelism is opt-in: both thread counts default to 1, so
#'   the default run is serial. `chain_threads` is how many of the `num_chains`
#'   chains run concurrently (default 1, at most `num_chains`); `chol_threads`
#'   is how many of a sweep's independent factorizations run concurrently
#'   (default 1, at most 5). The two levels nest, so the machine sees
#'   `chain_threads * chol_threads` threads and a run that exceeds the physical
#'   cores warns. `seed` (default 42) makes the run reproducible and is stable
#'   across chain counts and thread counts. See `validate_parallel()`.
#'
#' @return A named list with one element per chain (`chain1`, `chain2`, ...).
#'   Each chain is a list keyed by the record output names: a scalar trace is a
#'   numeric vector, a vector trace a list of vectors, a matrix trace a list of
#'   matrices, and a `mean()`/`sd()` summary a single matrix.
#'
#' @examples
#' \dontrun{
#' # Build a small synthetic problem
#' library(fmesher)
#' mesh <- fm_mesh_2d(loc.domain = rbind(c(0, 0), c(0, 10), c(10, 0), c(10, 10)),
#'                    max.edge = c(1, 3), cutoff = 0.6)
#' mats <- build_spde_matrices(mesh, manifold = "planar")
#' sim  <- generate_toy_data(mesh, num_year = 10, kappa = 1.5, seed = 1)
#'
#' Phi <- sim$Phi;  Y <- sim$y_mat
#' Gx  <- mats$K11; Gy <- mats$K22; Gxy <- mats$K12
#' C   <- Matrix::diag(mats$C)
#'
#' # 1. Defaults: EG prior, adaptive proposal, 3 chains, seed 42
#' fit <- run_gibbs_sampler(Phi, Y, Gx, Gy, Gxy, C,
#'                          num_iters = 2000, num_burn_in = 500)
#'
#' # 2. Priors: switch the SPDE-hyperparameter prior to PC
#' fit <- run_gibbs_sampler(Phi, Y, Gx, Gy, Gxy, C, 2000, 500,
#'   priors = list(mu     = list(mean = 15, prec = 0.01),
#'                 sigma2 = list(shape = 1, rate = 0.1),
#'                 theta  = list(type = "pc", lambda_kappa = 0.5,
#'                               lambda_v = 1, lambda_sigma = 1.2)))
#'
#' # 3. Proposal: a fixed covariance, or a longer adaptive warm-up
#' fit <- run_gibbs_sampler(Phi, Y, Gx, Gy, Gxy, C, 2000, 500,
#'   proposal = list(type = "fixed", cov = 0.02))          # cov * I
#' fit <- run_gibbs_sampler(Phi, Y, Gx, Gy, Gxy, C, 2000, 500,
#'   proposal = list(type = "haario", cov = 0.01, warmup = 200))
#'
#' # 4. Parallelism (opt-in; the default is serial) and reproducibility
#' fit <- run_gibbs_sampler(Phi, Y, Gx, Gy, Gxy, C, 2000, 500, num_chains = 3,
#'   parallel = list(chain_threads = 3, chol_threads = 2, seed = 123))
#' # 3 chains produced but run one at a time, on a machine with few cores:
#' fit <- run_gibbs_sampler(Phi, Y, Gx, Gy, Gxy, C, 2000, 500, num_chains = 3,
#'   parallel = list(chain_threads = 1))
#'
#' # 5. Record only what you need, thinned
#' fit <- run_gibbs_sampler(Phi, Y, Gx, Gy, Gxy, C, 2000, 500,
#'   record = list("sigma2", "theta", list(target = "beta", thin = 50)))
#' }
#' @export
run_gibbs_sampler <- function(Phi, Y, Gx, Gy, Gxy, C,
                              num_iters, num_burn_in, num_chains = 3L,
                              record = c("theta", "sigma2", "accept",
                                         "mean(beta)", "sd(beta)",
                                         "mean(mu)", "sd(mu)"),
                              thin = 1L,
                              priors = list(),
                              proposal = list(),
                              parallel = list()) {

  # Coerce to the types the C++ backend expects.
  Phi <- methods::as(Phi, "dgCMatrix")
  Gx  <- methods::as(Gx,  "dgCMatrix")
  Gy  <- methods::as(Gy,  "dgCMatrix")
  Gxy <- methods::as(Gxy, "dgCMatrix")
  Y   <- as.matrix(Y)
  C   <- as.numeric(C)

  # Dimensions, derived from the inputs.
  N <- nrow(Y)     # observations
  Tn <- ncol(Y)    # years / time points
  V <- ncol(Phi)   # mesh vertices (basis functions)

  # Consistency checks: fail in R, before anything reaches C++.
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
  num_chains <- .pos_int(num_chains, "num_chains")

  # Validate and translate the record into the normalized spec.
  spec <- validate_record(record, thin = thin, dims = list(V = V, T = Tn))

  # Validate and normalize the priors (fills defaults, broadcasts mu).
  prior_spec <- validate_priors(priors, dims = list(V = V))

  # Validate and normalize the MH proposal (fills defaults, builds cov).
  proposal_spec <- validate_proposal(proposal, num_burn_in = num_burn_in)

  # Validate and normalize the thread counts / seed (num_chains caps
  # chain_threads).
  parallel_spec <- validate_parallel(parallel, num_chains = num_chains)

  # Call the compiled multi-chain sampler.
  chains <- .run_gibbs_sampler_cpp(
    Phi, Y, Gx, Gy, Gxy, C, num_iters, num_burn_in, num_chains, spec,
    prior_spec, proposal_spec, parallel_spec
  )

  names(chains) <- paste0("chain", seq_along(chains))
  chains
}
