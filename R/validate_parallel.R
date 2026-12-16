# validate_parallel(): normalize the user's `parallel` list into the C++-facing
# parallel spec.
#
# The sampler parallelizes on two nested levels (nested OpenMP), with one
# thread count each:
#   chain_threads   how many of the independent Markov chains run concurrently.
#                   Chains are fully independent, so this scales near-linearly.
#   chol_threads    how many of the independent sparse Choleskys within one
#                   sweep of one chain run concurrently. Only the factorization
#                   barrier is parallel (RHS assembly, solves and sampling stay
#                   serial), so this scales sub-linearly.
# The two levels nest, so the machine sees chain_threads * chol_threads threads.
#
# num_chains and chain_threads are separate because they are different kinds of
# quantity: num_chains is a statistical choice (it changes inference and R-hat),
# while chain_threads only changes wall-clock. Keeping them apart allows N
# chains to run serially, or k at a time on a machine with fewer cores than
# chains.
#
# Parallelism is opt-in: both thread counts default to 1, so the default run is
# serial, reproducible, and never oversubscribes the machine. A good allocation
# for a budget of P physical cores is
#   chain_threads <- min(num_chains, P)                  # chains first
#   chol_threads  <- min(.MAX_CHOL_THREADS, P %/% chain_threads)
#
# `%||%` and `.check_names` are defined alongside the other validators
# (validate_record.R / validate_priors.R) and shared package-wide.

# A sweep submits at most 5 independent factorizations to the shared barrier:
# 3 from the MH block (Q_prop, Q_beta_curr, Q_beta_prop), 1 from ASIS, and 1
# from the centered mu update, which refactorizes only when the previous MH
# iteration accepted a new theta (4 on a reject, 5 on an accept). More threads
# than that would sit idle, so this is the hard cap on chol_threads.
.MAX_CHOL_THREADS <- 5L

.default_parallel <- function() {
  list(num_chains = 3L, chain_threads = 1L, chol_threads = 1L, seed = 42L)
}

# Physical cores, used only to warn about oversubscription. The sampler is
# compute-bound (sparse Cholesky and BLAS), so SMT / hyperthreads add little and
# the budget is sized by physical cores, not logical ones. detectCores() returns
# logical cores by default and `logical = FALSE` is not supported everywhere
# (it can return NA), so fall back physical -> logical -> 1.
.detect_cores <- function() {
  n <- tryCatch(parallel::detectCores(logical = FALSE),
                error = function(e) NA_integer_)
  if (is.na(n) || n < 1L)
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
# parallel : named list; any of num_chains / chain_threads / chol_threads / seed
#            may be omitted. Both thread counts default to 1 (serial).
# returns  : list(num_chains, chain_threads, chol_threads, seed), exactly what
#            the C++ ParallelConfig and the seed need.
validate_parallel <- function(parallel = list()) {
  if (is.null(parallel)) parallel <- list()
  if (!is.list(parallel))
    stop("`parallel` must be a (possibly empty) named list.", call. = FALSE)
  .check_names(parallel,
               c("num_chains", "chain_threads", "chol_threads", "seed"),
               "parallel")
  d <- .default_parallel()

  num_chains <- .pos_int(parallel$num_chains %||% d$num_chains,
                         "parallel$num_chains")
  chain_threads <- .pos_int(parallel$chain_threads %||% d$chain_threads,
                            "parallel$chain_threads")
  chol_threads <- .pos_int(parallel$chol_threads %||% d$chol_threads,
                           "parallel$chol_threads")

  seed <- parallel$seed %||% d$seed
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) ||
      seed != as.integer(seed) || seed < 0L)
    stop("`parallel$seed` must be a single non-negative integer.", call. = FALSE)
  seed <- as.integer(seed)

  # More chain threads than chains leaves threads with no chain to run.
  if (chain_threads > num_chains)
    stop("`parallel$chain_threads` (", chain_threads, ") must not exceed ",
         "`parallel$num_chains` (", num_chains, "): a thread would have no ",
         "chain to run.", call. = FALSE)

  # Beyond the per-sweep factorization count the extra threads would sit idle.
  if (chol_threads > .MAX_CHOL_THREADS)
    stop("`parallel$chol_threads` (", chol_threads, ") must not exceed ",
         .MAX_CHOL_THREADS, ": a sweep submits at most ", .MAX_CHOL_THREADS,
         " independent factorizations, so further threads would be idle.",
         call. = FALSE)

  # The two levels nest, so the machine sees the product. Warn rather than
  # clamp: oversubscribing can be deliberate, and the thread counts are the
  # caller's explicit choice.
  demand <- chain_threads * chol_threads
  if (demand > 1L) {
    cores <- .detect_cores()
    if (demand > cores)
      warning("`parallel`: ", chain_threads, " chain thread(s) x ",
              chol_threads, " factorization thread(s) = ", demand,
              " threads on ", cores,
              " physical core(s) oversubscribes the machine; threads will ",
              "contend.", call. = FALSE)
  }

  list(num_chains    = num_chains,
       chain_threads = chain_threads,
       chol_threads  = chol_threads,
       seed          = seed)
}
