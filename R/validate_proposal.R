# validate_proposal(): normalize the user's `proposal` list into the C++-facing
# proposal spec.
#
# The block Metropolis-Hastings update (BlockMHStep) draws theta-proposals
# through a ProposalStrategy. Two are implemented:
#   "fixed"   constant proposal covariance (FixedProposal).
#   "haario"  adaptive: Robbins-Monro scaling of an online covariance toward
#             0.234 acceptance, after a warm-up of fixed proposals
#             (ProposalHaario). This is the default.
# Adding a type is one branch here plus one in the C++ factory make_proposal();
# BlockMHStep and the engine use only the abstract ProposalStrategy interface
# and do not change.
#
# Every proposal lives in the 4-D hyperparameter space (kappa, sigma_beta, v1,
# v2) and shares a base covariance `cov`; adaptive types add their own knobs
# (haario: `warmup`). Hence a typed list rather than a flat argument list.
#
# `%||%`, `.pos_scalar` and `.check_names` are defined alongside the other
# validators (validate_record.R / validate_priors.R) and shared package-wide.

# Length of the SPDE hyperparameter vector: fixed by the model (the C++ side is
# built on Eigen::Vector4d / Matrix4d). The proposal covariance is D x D.
.D_THETA <- 4L

.default_proposal <- function() list(type = "haario", cov = 0.01, warmup = 100L)

# cov: a positive scalar (-> scale * I_D) or a D x D symmetric positive-definite
# matrix. Always returned as a plain D x D numeric matrix for C++.
.normalize_cov <- function(cov, what) {
  if (is.null(cov)) cov <- .default_proposal()$cov
  if (is.matrix(cov)) {
    if (nrow(cov) != .D_THETA || ncol(cov) != .D_THETA)
      stop("`", what, "` must be a ", .D_THETA, "x", .D_THETA, " matrix, got ",
           nrow(cov), "x", ncol(cov), ".", call. = FALSE)
    if (!all(is.finite(cov)))
      stop("`", what, "` must be finite.", call. = FALSE)
    if (!isSymmetric(unname(cov)))
      stop("`", what, "` must be symmetric.", call. = FALSE)
    if (inherits(try(chol(cov), silent = TRUE), "try-error"))
      stop("`", what, "` must be positive definite.", call. = FALSE)
    return(matrix(as.numeric(cov), .D_THETA, .D_THETA))
  }
  diag(.pos_scalar(cov, what), .D_THETA)          # scalar scale -> scale * I
}

.validate_proposal_fixed <- function(p) {
  .check_names(p, c("type", "cov"), 'proposal (type = "fixed")')
  list(type   = "fixed",
       cov    = .normalize_cov(p$cov, "proposal$cov"),
       warmup = 0L)                                # unused by fixed; sent as 0
}

.validate_proposal_haario <- function(p, num_burn_in) {
  .check_names(p, c("type", "cov", "warmup"), 'proposal (type = "haario")')
  if (is.null(p$warmup)) {
    # Default: the nominal cap (100), capped at half of burn-in so there is
    # always room left to adapt, for any num_burn_in.
    warmup <- min(.default_proposal()$warmup, as.integer(num_burn_in %/% 2L))
  } else {
    warmup <- p$warmup
    if (!is.numeric(warmup) || length(warmup) != 1L || is.na(warmup) ||
        warmup != as.integer(warmup) || warmup < 0L)
      stop("`proposal$warmup` must be a single non-negative integer.", call. = FALSE)
    warmup <- as.integer(warmup)
    # Haario adapts only during burn-in, so a warm-up reaching into or past
    # burn-in leaves no room to adapt. Reject an explicit value that does so;
    # the auto-chosen default above is already capped.
    if (warmup >= num_burn_in)
      stop("`proposal$warmup` (", warmup, ") must be less than num_burn_in (",
           num_burn_in, "): adaptation runs only during burn-in.", call. = FALSE)
  }
  list(type   = "haario",
       cov    = .normalize_cov(p$cov, "proposal$cov"),
       warmup = as.integer(warmup))
}

# Public: validate and normalize the `proposal` list.
# proposal    : named list; `type` selects the strategy, the rest are its
#               parameters (any omitted one takes its default).
# num_burn_in : the sampler's burn-in, used to bound the haario warm-up.
# returns     : list(type, cov = D x D matrix, warmup = integer)
validate_proposal <- function(proposal = list(), num_burn_in) {
  if (is.null(proposal)) proposal <- list()
  if (!is.list(proposal))
    stop("`proposal` must be a (possibly empty) named list.", call. = FALSE)
  type <- proposal$type %||% .default_proposal()$type
  if (!is.character(type) || length(type) != 1L || !type %in% c("haario", "fixed"))
    stop('`proposal$type` must be "haario" or "fixed".', call. = FALSE)
  switch(type,
    fixed  = .validate_proposal_fixed(proposal),
    haario = .validate_proposal_haario(proposal, num_burn_in)
  )
}
