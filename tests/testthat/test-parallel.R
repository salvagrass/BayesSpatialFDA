# Tests for validate_parallel(): the serial-by-default contract, the two thread
# counts and their caps, the oversubscription warning, physical-core detection,
# and the validation error paths. The chain count is an argument of
# run_gibbs_sampler(), not a field of `parallel`, and is passed in here. Pure R.

vpar <- function(p = list(), num_chains = 3L) {
  validate_parallel(p, num_chains = num_chains)
}

test_that("omitted parallel gives a serial, reproducible default", {
  d <- vpar()
  expect_equal(d$chain_threads, 1L)   # parallelism is opt-in
  expect_equal(d$chol_threads, 1L)
  expect_equal(d$seed, 42L)
})

test_that("the spec holds exactly the fields the C++ side reads", {
  expect_named(vpar(), c("chain_threads", "chol_threads", "seed"))
  expect_true(all(vapply(vpar(), is.integer, logical(1))))
})

test_that("the chain count is not a field of the returned spec", {
  expect_false("num_chains" %in% names(vpar()))
  expect_false("num_chains" %in% names(vpar(list(chain_threads = 2L),
                                            num_chains = 4L)))
})

test_that("partial lists keep the defaults for the omitted fields", {
  expect_equal(vpar(list(chol_threads = 3L))$chain_threads, 1L)
  expect_equal(vpar(list(seed = 7L))$chain_threads, 1L)
  expect_equal(vpar(list(chain_threads = 2L), num_chains = 5L)$seed, 42L)
  expect_equal(vpar(list(chain_threads = 2L), num_chains = 5L)$chol_threads, 1L)
})

test_that("explicit thread counts pass through unchanged", {
  p <- vpar(list(chain_threads = 2L, chol_threads = 3L), num_chains = 4L)
  expect_equal(p$chain_threads, 2L)
  expect_equal(p$chol_threads, 3L)
})

test_that("chain_threads may equal num_chains but not exceed it", {
  expect_equal(
    suppressWarnings(vpar(list(chain_threads = 3L), num_chains = 3L))$chain_threads,
    3L
  )
  expect_error(vpar(list(chain_threads = 3L), num_chains = 2L), "chain_threads")
  expect_error(vpar(list(chain_threads = 3L), num_chains = 2L), "num_chains")
  # the default num_chains is 3, so 4 chain threads is already too many
  expect_error(vpar(list(chain_threads = 4L)), "chain_threads")
})

test_that("chol_threads is capped at the per-sweep factorization count (5)", {
  expect_equal(
    suppressWarnings(vpar(list(chol_threads = 5L)))$chol_threads, 5L
  )
  expect_error(vpar(list(chol_threads = 6L)), "chol_threads")
  expect_error(vpar(list(chol_threads = 6L)), "5")
  expect_equal(.MAX_CHOL_THREADS, 5L)
})

test_that("a serial default never warns about oversubscription", {
  expect_silent(vpar())
  expect_silent(vpar(list(), num_chains = 64L))      # produced, not concurrent
  expect_silent(vpar(list(seed = 1L), num_chains = 64L))
})

test_that("oversubscription warns on the product of the two levels", {
  # 5 x 5 = 25 threads exceeds any plausible physical core count here
  expect_warning(
    vpar(list(chain_threads = 5L, chol_threads = 5L), num_chains = 5L),
    "oversubscribes"
  )
  # the message reports the product
  expect_warning(
    vpar(list(chain_threads = 5L, chol_threads = 5L), num_chains = 5L),
    "25"
  )
})

test_that("core detection returns a usable positive integer", {
  n <- .detect_cores()
  expect_true(is.integer(n))
  expect_length(n, 1L)
  expect_false(is.na(n))
  expect_true(n >= 1L)
  # physical cores never exceed logical ones
  expect_true(n <= parallel::detectCores())
})

test_that("seed accepts 0 and non-negative integers, rejects the rest", {
  expect_equal(vpar(list(seed = 0L))$seed, 0L)
  expect_equal(vpar(list(seed = 12345L))$seed, 12345L)
  expect_error(vpar(list(seed = -1L)), "seed")
  expect_error(vpar(list(seed = 1.5)), "seed")
  expect_error(vpar(list(seed = c(1L, 2L))), "seed")
  expect_error(vpar(list(seed = NA_integer_)), "seed")
})

test_that("the thread counts reject non-positive and non-integer values", {
  for (f in c("chain_threads", "chol_threads")) {
    expect_error(vpar(stats::setNames(list(0L), f)), f)
    expect_error(vpar(stats::setNames(list(-2L), f)), f)
    expect_error(vpar(stats::setNames(list(2.5), f)), f)
    expect_error(vpar(stats::setNames(list(NA_integer_), f)), f)
    expect_error(vpar(stats::setNames(list(c(1L, 2L)), f)), f)
    expect_error(vpar(stats::setNames(list("2"), f)), f)
  }
})

test_that("num_chains is validated as a positive integer", {
  for (bad in list(0L, -2L, 2.5, NA_integer_, c(1L, 2L), "2")) {
    expect_error(vpar(list(), num_chains = bad), "num_chains")
  }
})

test_that("unknown and malformed parallel specs are rejected", {
  # num_chains is an argument of run_gibbs_sampler(), not a field here
  expect_error(vpar(list(num_chains = 2L)), "num_chains")
  expect_error(vpar(list(cores = 8L)), "cores")
  expect_error(vpar(list(threads_per_chain = 2L)), "threads_per_chain")
  expect_error(vpar(list(nchains = 2L)), "nchains")
  expect_error(validate_parallel("serial", num_chains = 3L), "named list")
  expect_error(validate_parallel(42, num_chains = 3L), "named list")
})

test_that("NULL and empty lists both mean 'all defaults'", {
  expect_identical(validate_parallel(NULL, num_chains = 3L), vpar(list()))
  expect_identical(validate_parallel(list(), num_chains = 3L), vpar(list()))
})
