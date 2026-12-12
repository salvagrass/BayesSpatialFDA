# =====================================================================
# validate_record(): lower the user's friendly `record` strings into the
# normalized, C++-facing spec (one list per record entry).
#
# The core trick: a string like "mean(beta[,2])" is itself valid R code,
# so we let R PARSE it with str2lang() into a "language object" (an
# unevaluated call / symbol tree) and then WALK that tree, rather than
# regex-parsing the string ourselves.
#
#   str2lang("beta")          -> a symbol:  `beta`
#   str2lang("mu[4]")         -> a call:    `[`(mu, 4)
#   str2lang("beta[,2]")      -> a call:    `[`(beta, <missing>, 2)
#   str2lang("mean(beta[,2])")-> a call:    mean( `[`(beta, <missing>, 2) )
#
# For a call `e`, e[[1]] is the function symbol and e[[2]], e[[3]], ...
# are its arguments. An empty index (the "," in beta[,2]) is the *missing
# argument*, a symbol whose name is "".
# =====================================================================

`%||%` <- function(x, y) if (is.null(x)) y else x

# --- target registry -------------------------------------------------
# Maps the user-facing alias to the real ModelState/SamplerMemory field
# and the number of index dimensions it has.
#   ndim 2 -> matrix (rows, cols) ; 1 -> vector ; 0 -> scalar
# `burnin` is the per-target default for whether the burn-in iterations are
# kept. Posterior parameters drop them (they are not stationary draws); the
# acceptance flag keeps them, so one can watch the proposal adapt during
# burn-in. The list form can override this per entry (list(target=, burnin=)).
.record_targets <- function() list(
  beta   = list(field = "spatial_coeffs",       ndim = 2L, burnin = FALSE),
  mu     = list(field = "gp_mean",              ndim = 1L, burnin = FALSE),
  theta  = list(field = "spde_hyperparameters", ndim = 1L, burnin = FALSE),
  sigma2 = list(field = "error_variance",       ndim = 0L, burnin = FALSE),
  accept = list(field = "new_theta",            ndim = 0L, burnin = TRUE)  # mem.new_theta
)

# Size of each index dimension, used for bounds-checking.
# theta is fixed length 4; beta/mu depend on the problem dims = list(V, T).
.dim_sizes <- function(alias, dims) switch(alias,
  beta   = c(dims$V, dims$T),
  mu     = dims$V,
  theta  = 4L,
  sigma2 = integer(0),
  accept = integer(0)
)

# A missing index argument (the empty slot in beta[,2]) is a symbol "".
.is_missing <- function(a) is.symbol(a) && !nzchar(as.character(a))

# --- step 1: peel off an optional reducer ----------------------------
# "mean(beta)" / "sd(beta)" -> reducer + inner expression; else "none".
.split_reducer <- function(e) {
  if (is.call(e)) {
    head <- as.character(e[[1]])
    if (head %in% c("mean", "sd")) {
      if (length(e) != 2L)
        stop("reducer '", head, "()' takes exactly one argument", call. = FALSE)
      return(list(reducer = head, inner = e[[2]]))
    }
  }
  list(reducer = "none", inner = e)
}

# --- step 2: split the inner expression into target + index slots ----
# Bare symbol  -> whole object, no slots.
# `[` call     -> target alias + the raw index arguments (may be missing).
.parse_target <- function(inner) {
  if (is.symbol(inner))
    return(list(alias = as.character(inner), slots = list()))
  if (is.call(inner) && identical(inner[[1]], as.symbol("[")))
    return(list(alias = as.character(inner[[2]]),
                slots = as.list(inner)[-(1:2)]))   # drop `[` and the target
  stop("unsupported record expression", call. = FALSE)
}

# --- step 3: turn one index slot into a 1-based integer selection ----
# Returns NULL for "all" (a missing slot). Evaluates literals like
# 4, c(1,4,7), 1:3 in baseenv() (so `c`/`:` resolve but user vars don't),
# then bounds-checks against the dimension size.
.eval_index <- function(slot, size, alias) {
  if (.is_missing(slot)) return(NULL)                 # NULL == all
  v <- tryCatch(eval(slot, baseenv()),
                error = function(e)
                  stop("cannot parse index for '", alias, "'", call. = FALSE))
  if (!is.numeric(v) || any(v != as.integer(v)))
    stop("indices for '", alias, "' must be whole numbers", call. = FALSE)
  v <- as.integer(v)
  if (any(v < 1L | v > size))
    stop("index out of range for '", alias, "' (valid 1..", size, ")", call. = FALSE)
  v
}

# --- step 4: build the auto name (unique, human-readable, 1-based) ----
# whole:        beta        | reducer: beta_mean
# vector slice: mu_4        | matrix slice: beta_c2 , beta_r1 , beta_r1_c2
.make_name <- function(alias, ndim, sel, reducer) {
  tag <- character(0)
  if (ndim == 1L && !is.null(sel[[1]]))
    tag <- paste(sel[[1]], collapse = "-")
  if (ndim == 2L) {
    if (!is.null(sel[[1]])) tag <- c(tag, paste0("r", paste(sel[[1]], collapse = "-")))
    if (!is.null(sel[[2]])) tag <- c(tag, paste0("c", paste(sel[[2]], collapse = "-")))
  }
  red <- if (reducer != "none") reducer else character(0)
  paste(c(alias, tag, red), collapse = "_")
}

# --- parse ONE record entry into the normalized spec -----------------
# `entry` is a string ("mean(beta)") or the list escape hatch
# list(target = "beta[,2]", thin = 5, name = "my_col").
.parse_one <- function(entry, thin, dims) {
  user_name   <- NULL
  user_burnin <- NULL
  if (is.list(entry)) {                 # escape hatch for per-record options
    thin        <- entry$thin %||% thin
    user_name   <- entry$name
    user_burnin <- entry$burnin         # NULL unless the user set it
    entry       <- entry$target
  }
  stopifnot(is.character(entry), length(entry) == 1L)

  e  <- str2lang(entry)                 # parse string -> language object
  rr <- .split_reducer(e)               # reducer + inner
  tt <- .parse_target(rr$inner)         # alias + index slots

  meta <- .record_targets()[[tt$alias]]
  if (is.null(meta))
    stop("unknown record target '", tt$alias, "'; valid: ",
         paste(names(.record_targets()), collapse = ", "), call. = FALSE)

  ndim  <- meta$ndim
  sizes <- .dim_sizes(tt$alias, dims)
  n_slots <- length(tt$slots)

  # either whole object (0 slots) or exactly one slot per dimension
  if (n_slots != 0L && n_slots != ndim)
    stop("'", tt$alias, "' expects ", ndim, " index dimension(s), got ", n_slots,
         call. = FALSE)

  # resolve each dimension's selection (1-based) or NULL = all
  # NB: use lapply, not `sel[[d]] <- .eval_index(...)` in a loop. A missing
  # slot evaluates to NULL, and `sel[[d]] <- NULL` *deletes* that list element
  # rather than storing NULL, which corrupts the length when the empty slot is
  # not the last one (e.g. "beta[1,]").
  sel <- vector("list", ndim)           # length 0 for scalar targets
  if (n_slots == ndim && ndim > 0L)
    sel <- lapply(seq_len(ndim),
                  function(d) .eval_index(tt$slots[[d]], sizes[d], tt$alias))

  # shape = dimensions that survive. A dim "collapses" iff exactly one
  # element is picked there. remaining 0/1/2 -> scalar/vector/matrix.
  collapsed <- vapply(sel, function(s) !is.null(s) && length(s) == 1L, logical(1))
  remaining <- ndim - sum(collapsed)
  shape     <- c("scalar", "vector", "matrix")[remaining + 1L]

  # store selections 0-based for C++. vector/scalar use rows; matrix uses both.
  rows <- integer(0); cols <- integer(0)
  if (ndim >= 1L && !is.null(sel[[1]])) rows <- as.integer(sel[[1]] - 1L)
  if (ndim >= 2L && !is.null(sel[[2]])) cols <- as.integer(sel[[2]] - 1L)

  # result dimensions the C++ recorder preallocates. Matches the (n x 1)
  # orientation make_matrix_extractor uses for a vector slice, so a row slice
  # beta[r,] reports nrow = number of columns, ncol = 1.
  len_dim <- function(d) if (is.null(sel[[d]])) sizes[d] else length(sel[[d]])
  if (shape == "scalar") {
    nrow <- 1L; ncol <- 1L
  } else if (shape == "vector") {
    if (ndim == 1L) {
      nrow <- len_dim(1L)                 # whole/subset of a 1-D field
    } else {                              # ndim 2: one dim collapsed, keep the survivor
      lr <- len_dim(1L); lc <- len_dim(2L)
      nrow <- if (lr == 1L) lc else lr
    }
    ncol <- 1L
  } else {                               # matrix
    nrow <- len_dim(1L); ncol <- len_dim(2L)
  }

  # keep burn-in? per-entry override (list form) falls back to the target
  # default. C++ turns this into num_skip (0 if TRUE, else num_burn_in).
  include_burnin <- user_burnin %||% meta$burnin
  if (!is.logical(include_burnin) || length(include_burnin) != 1L ||
      is.na(include_burnin))
    stop("'burnin' for '", tt$alias, "' must be a single TRUE/FALSE",
         call. = FALSE)

  list(
    field   = meta$field,
    name    = user_name %||% .make_name(tt$alias, ndim, sel, rr$reducer),
    reducer = rr$reducer,
    shape   = shape,
    rows    = rows,
    cols    = cols,
    nrow    = as.integer(nrow),
    ncol    = as.integer(ncol),
    burnin  = include_burnin,
    thin    = as.integer(thin)
  )
}

# --- public: validate + translate the whole `record` vector ----------
# record : character vector (or list) of record expressions
# thin   : default thinning, overridable per entry via the list form
# dims   : list(V = n_vertices, T = n_years) for bounds-checking
# returns: list of normalized specs, one per entry, with unique names.
validate_record <- function(record, thin = 1L, dims) {
  if (is.character(record)) record <- as.list(record)
  specs <- lapply(record, .parse_one, thin = thin, dims = dims)

  nm  <- vapply(specs, `[[`, character(1), "name")
  dup <- unique(nm[duplicated(nm)])
  if (length(dup))
    stop("duplicate record names: ", paste(dup, collapse = ", "),
         " (give an explicit name via list(target=, name=))", call. = FALSE)

  specs
}
