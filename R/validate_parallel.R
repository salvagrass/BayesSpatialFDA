# validate_parallel(): normalize the user's `parallel` list into the C++-facing
# parallel spec.
#
# The sampler parallelizes on two nested levels (nested OpenMP):
#   chains          the independent Markov chains run concurrently;
#   factorizations  within a chain, the ~4 independent sparse Choleskys of
#                     each sweep run concurrently.
# These are different kinds of quantity, so the contract treats them so:
#   num_chains  a statistical choice (it changes inference / R-hat, not just
#               speed): the user sets it directly and we never derive it.
#   cores       a resource budget (it changes only wall-clock; results are
#               identical): the user states the machine budget and we split it
#               into the per-chain factorization fan-out.
# Factorization threads have nothing to parallelize beyond the handful of
# Choleskys per sweep, so the per-chain count is capped (see below).
#
# `%||%` and `.check_names` are defined alongside the other validators
# (validate_record.R / validate_priors.R) and shared package-wide.

# Only ~4 independent factorizations exist per sweep (3 from the MH block + 1
# ASIS; mu occasionally), so more than this many threads per chain would sit
# idle. The budget split is capped here.
.MAX_CHOL_THREADS <- 4L

.default_parallel <- function() list(num_chains = 3L, cores = NULL, seed = 42L)

# Number of usable cores, for the default budget. detectCores() can return NA
# on some platforms; fall back to a safe single core.
.detect_cores <- function() {
  n <- tryCatch(parallel::detectCores(), error = function(e) NA_integer_)
  if (is.na(n) || n < 1L) 1L else as.integer(n)
}

.pos_int <- function(x, what) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) ||
      x != as.integer(x) || x < 1L)
    stop("`", what, "` must be a single positive integer.", call. = FALSE)
  as.integer(x)
}

# Public: validate and normalize the `parallel` list.
# parallel : named list; any of num_chains / cores / seed may be omitted.
# returns  : list(num_chains, threads_per_chain, seed): exactly what the C++
#            ParallelConfig and the seed need, with the budget already split.
validate_parallel <- function(parallel = list()) {
  if (is.null(parallel)) parallel <- list()
  if (!is.list(parallel))
    stop("`parallel` must be a (possibly empty) named list.", call. = FALSE)
  .check_names(parallel, c("num_chains", "cores", "seed"), "parallel")
  d <- .default_parallel()

  num_chains <- .pos_int(parallel$num_chains %||% d$num_chains, "parallel$num_chains")
  cores      <- .pos_int(parallel$cores      %||% .detect_cores(), "parallel$cores")

  seed <- parallel$seed %||% d$seed
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) ||
      seed != as.integer(seed) || seed < 0L)
    stop("`parallel$seed` must be a single non-negative integer.", call. = FALSE)
  seed <- as.integer(seed)

  # Split the core budget across chains, fairly:
  #   cores %/% num_chains   : an even share of the budget per chain;
  #   min(.MAX_CHOL_THREADS) : never exceed the number of concurrent Choleskys
  #                            (extra threads would be idle);
  #   max(1L)                : at least one thread per chain, even when there
  #                            are fewer cores than chains.
  threads_per_chain <- max(1L, min(.MAX_CHOL_THREADS, cores %/% num_chains))

  # Demand exceeds the budget only when there are fewer cores than chains.
  # Chains are the statistical priority, so keep them all at one thread and
  # warn, rather than silently dropping chains.
  if (num_chains * threads_per_chain > cores)
    warning("`parallel`: ", num_chains, " chains on ", cores,
            " core(s) oversubscribes the machine; threads will contend.",
            call. = FALSE)

  list(num_chains = num_chains, threads_per_chain = threads_per_chain, seed = seed)
}
