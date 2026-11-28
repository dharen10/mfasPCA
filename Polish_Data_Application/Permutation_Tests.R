# Eigenvalue-based permutation tests for mfasPCA and STPCA.
# The application permutes entire regional score or coefficient rows while
# holding the fitted representation and spatial weights fixed.
# Omnibus tests use every eigenvalue, with Holm adjustment across signs.
# Componentwise and complete-tail diagnostics use separate within-sign Holm
# families, subject to the numerical rank and sign-count checks below.
# The plus-one Monte Carlo p-value counts ties in the greater tail.
# These are conditional randomisation procedures, not population-rank tests.
# A column of permutation_indices gives the regional rows for one draw.
# The optional observed_fit and perms arguments allow sensitivity fits to
# use the same regional permutations without regenerating them.

.rt_scalar <- function(x, name, lower = -Inf, upper = Inf, integer = FALSE) {
  if (!is.numeric(x) || is.complex(x) || length(x) != 1L || !is.finite(x) ||
      x < lower || x > upper || (integer && x != floor(x)))
    stop(name, " must be a finite ", if (integer) "integer " else "number ",
         "in [", lower, ", ", upper, "].", call. = FALSE)
  invisible(x)
}
.rt_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x))
    stop(name, " must be TRUE or FALSE.", call. = FALSE)
}
.rt_matrix <- function(x, name) {
  if (!is.matrix(x) || !is.numeric(x) || is.complex(x) ||
      any(dim(x) < 1L) || any(!is.finite(x)))
    stop(name, " must be a nonempty, finite, real numeric matrix.", call. = FALSE)
  x
}
.rt_controls <- function(alpha, rank_tests) {
  .rt_scalar(alpha, "alpha", 0, 1)
  if (alpha == 0 || alpha == 1) stop("alpha must be strictly between 0 and 1.")
  .rt_flag(rank_tests, "rank_tests")
}
.rt_rng <- function() list(
  kind = RNGkind(),
  seed = get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE,
              ifnotfound = NULL))
.rt_close <- function(a, b, scale = NULL, tolerance = 1e-10) {
  if (!identical(dim(a), dim(b)) || length(a) != length(b) ||
      any(!is.finite(a)) || any(!is.finite(b))) return(FALSE)
  if (is.null(scale)) scale <- max(c(0, abs(a), abs(b)))
  if (!is.finite(scale) || scale < 0) return(FALSE)
  max(c(0, abs(a - b))) <= tolerance * scale
}
.rt_weights <- function(W, n, region_ids = NULL) {
  W <- .rt_matrix(W, "W")
  if (!identical(dim(W), c(as.integer(n), as.integer(n))))
    stop("W must be n x n, in the same region order as the features.")
  # Check labels when BOTH sides provide them; never silently reorder data.
  if (!is.null(region_ids)) {
    if (!is.null(rownames(W)) && !identical(rownames(W), region_ids))
      stop("W row names and feature row names differ; verify regional order.")
    if (!is.null(colnames(W)) && !identical(colnames(W), region_ids))
      stop("W column names and feature row names differ; verify regional order.")
  }
  W
}
.rt_processed_W <- function(W) {
  # Matches the original symmetrisation + global normalisation; not row scaling.
  G <- 0.5 * (W + t(W))
  total <- sum(G)
  if (!is.finite(total) || total <= 0)
    stop("The symmetrised spatial weights must have a finite positive total.")
  G <- G / total
  if (any(!is.finite(G))) stop("Processed weights are non-finite.")
  G
}

# Try to recover the processed W actually used inside the fitted object.
.discover_W_used <- function(CM, W_raw) {
  expected <- .rt_processed_W(W_raw)
  candidates <- list(CM)
  for (top in c("meta", "control", "info", "args", "settings", "config"))
    if (is.list(CM[[top]])) candidates[[length(candidates) + 1L]] <- CM[[top]]
  for (z in candidates) for (nm in c("W_used", "W_s", "Wnorm", "W")) {
    if (!is.null(z[[nm]]) && is.matrix(z[[nm]])) {
      G <- .rt_matrix(z[[nm]], paste0("CM$", nm))
      if (!.rt_close(G, expected))
        stop("Stored processed W does not match the supplied weight convention.")
      return(G)
    }
  }
  # Require the actual fitted matrix.
  stop("The fit must return W_used (or a verified alias); do not substitute weights.")
}

# Recover pre-spatial features, not truncated/rotated component scores.
.discover_X_used <- function(CM) {
  # The mfasPCA object should contain the stacked univariate FPC score matrix.
  # X is the preferred name used for the mfasPCA eigenanalysis: Z = X' W_used X.
  # C is accepted as a duplicate name used by some permutation routines.
  for (nm in c("X", "C", "features", "scores_pre", "scores0", "X_used")) {
    if (!is.null(CM[[nm]]) && is.matrix(CM[[nm]]))
      return(.rt_matrix(CM[[nm]], paste0("CM$", nm)))
  }
  # A complete orthogonal rotation can preserve eigenvalues, but arbitrary
  # stored scores need not be complete. Do not guess that equivalence here.
  stop("The fit must return its pre-spatial feature matrix X; CM$scores is not substituted.")
}

.rt_validate_XS <- function(XS) {
  if (!inherits(XS, "multiFunData") || !length(XS))
    stop("XS must be a nonempty multiFunData object.")
  n <- nrow(XS[[1L]]@X)
  if (n < 2L) stop("At least two regions are required.")
  for (j in seq_along(XS)) {
    Y <- XS[[j]]@X
    if (!is.matrix(Y) || nrow(Y) != n)
      stop("All functional variables must have the same regional rows.")
    # Missing curves may be handled by the fitting function. Only fitted
    # feature matrices and resulting spectra must be finite in this script.
    if (!is.numeric(Y) || is.complex(Y) || any(is.infinite(Y)))
      stop("Functional input must be real numeric, without infinite entries.")
    a <- rownames(XS[[1L]]@X); b <- rownames(Y)
    if (!is.null(a) && !is.null(b) && !identical(a, b))
      stop("Regional names/order differ across functional variables.")
  }
  n
}

# Permute rows (regions) of a multiFunData; retained as a small utility.
.permute_XS_rows <- function(XS) {
  n <- .rt_validate_XS(XS)
  idx <- sample(seq_len(n))
  XSperm <- XS
  for (j in seq_along(XSperm)) XSperm[[j]]@X <- XS[[j]]@X[idx, , drop = FALSE]
  XSperm
}
.rt_valid_index <- function(idx, n) {
  is.numeric(idx) && length(idx) == n && all(is.finite(idx)) &&
    all(sort(idx) == seq_len(n))
}
.rt_permutation_input <- function(perms, n, nperm, nperm_missing, seed,
                                  region_ids = NULL) {
  if (!is.null(perms) && !is.null(seed))
    stop("Supply either perms or seed, not both; supplied indices are not regenerated.")
  if (!is.null(seed)) .rt_scalar(seed, "seed", 0, .Machine$integer.max, TRUE)
  if (is.null(perms)) {
    .rt_scalar(nperm, "nperm", 1, .Machine$integer.max, TRUE)
    return(list(perms = NULL, B = as.integer(nperm), origin = "drawn_in_call"))
  }
  perms <- .rt_matrix(perms, "perms")
  if (nrow(perms) != n)
    stop("perms must be n x B, one permutation per COLUMN. Transpose B x n input explicitly.")
  if (!nperm_missing) {
    .rt_scalar(nperm, "nperm", 1, .Machine$integer.max, TRUE)
    if (nperm != ncol(perms)) stop("Explicit nperm disagrees with ncol(perms).")
  }
  for (b in seq_len(ncol(perms)))
    if (!.rt_valid_index(perms[, b], n)) stop("Invalid permutation in column ", b, ".")
  if (!is.null(region_ids) && !is.null(rownames(perms)) &&
      !identical(region_ids, rownames(perms)))
    stop("perms row names do not match fixed regional locations.")
  storage.mode(perms) <- "integer"
  list(perms = perms, B = ncol(perms), origin = "supplied_indices")
}

# Optional helper for explicit reuse between calls. Identity/repeated draws
# are permitted: draws are independent random permutations with replacement.
# A supplied matrix is checked for permutations, not for a random design.
draw_perms <- function(n, nperm = 199, seed = NULL, region_ids = NULL) {
  .rt_scalar(n, "n", 2, .Machine$integer.max, TRUE)
  info <- .rt_permutation_input(NULL, n, nperm, FALSE, seed)
  if (!is.null(region_ids) && length(region_ids) != n)
    stop("region_ids must have length n.")
  if (!is.null(seed)) set.seed(seed)
  before <- .rt_rng()
  P <- matrix(NA_integer_, nrow = n, ncol = info$B)
  for (b in seq_len(info$B)) P[, b] <- sample.int(n)
  rownames(P) <- region_ids
  attr(P, "seed") <- seed
  attr(P, "RNGkind") <- RNGkind()
  attr(P, "rng_before") <- before
  attr(P, "rng_after") <- .rt_rng()
  attr(P, "orientation") <- "n x B; one permutation per column"
  P
}

## ----------------------------------------------------------------------
## Full spectra and numerical-zero classification (not eigenvalue truncation)
## ----------------------------------------------------------------------

# Build Z = X' W X and return the COMPLETE, algebraically ordered spectrum.
.get_lambda_Z <- function(X, W, J, use_rspec = TRUE) {
  X <- .rt_matrix(X, "X")
  if (J != ncol(X)) stop("Full-spectrum inference requires J = ncol(X).")
  # Both signs require the complete spectrum.
  Z <- crossprod(X, W %*% X)
  vals <- base::eigen(Z, symmetric = TRUE, only.values = TRUE)$values
  sort(as.numeric(vals), decreasing = TRUE)
}
.rt_spectrum <- function(x, q, label) {
  if (!is.numeric(x) || is.complex(x) || length(x) != q || any(!is.finite(x)))
    stop(label, " must contain exactly ", q, " finite real eigenvalues.")
  if (any(diff(x) > 0)) stop(label, " is not in decreasing algebraic order.")
  as.numeric(x)
}
.rt_kernel_scale <- function(X, G) {
  a <- base::norm(X, type = "2")
  g <- base::norm(G, type = "2")
  s <- a^2 * g
  if (any(!is.finite(c(a, g, s))) || (a > 0 && g > 0 && s == 0))
    stop("Kernel norm scale overflowed/underflowed; no replacement scale was inserted.")
  list(feature_norm = a, weight_norm = g, scale = s)
}
.rt_centering <- function(A) {
  # Numerical verification only. A is never centred here. The per-column
  # tolerance is scale-relative, with no unit-scale floor or data alteration.
  means <- colMeans(A)
  scale <- apply(abs(A), 2L, max)
  tol <- 100 * .Machine$double.eps * scale
  list(verified = all(abs(means) <= tol), column_means = means,
       column_tolerances = tol, convention = "100 * eps * max(abs(column))")
}
.rt_zero_policy <- function(X, G, method, zero_eps = NULL,
                            require_centered = FALSE) {
  s <- .rt_kernel_scale(X, G)
  n <- nrow(X); q <- ncol(X)
  centering <- .rt_centering(X)
  if (require_centered && !centering$verified)
    stop("STPCA A is not numerically column-centred. Supply the original centred A; it will not be changed here.")
  # mfasPCA: retain the existing absolute epsilon, rather than silently changing
  # its established numerical convention to the new STPCA convention.
  if (method == "mfasPCA") {
    .rt_scalar(zero_eps, "zero_eps", 0)
    tau <- zero_eps
    rule <- "mfasPCA_existing_absolute_epsilon"
    rank_bound <- min(n, q)  # DO NOT assume centred functional scores.
  } else {
    # Our documented STPCA convention, fixed before permutation draws:
    # ||A' P' G P A||_2 <= ||A||_2^2 ||G||_2 for every row permutation P.
    # Multiplying A by c multiplies both eigenvalues and tau by c^2.
    # This is a resolution convention, NOT an exact-zero/population-rank test
    # and NOT a universal BLAS/LAPACK backward-error bound. Tiny genuine
    # eigenvalues can be numerically unresolved at this scale.
    tau <- max(n, q) * .Machine$double.eps * s$scale
    if (!is.finite(tau) || (s$scale > 0 && tau == 0))
      stop("STPCA numerical-zero tolerance overflowed/underflowed.")
    rule <- "STPCA_max_dimension_eps_product_norm_v1"
    rank_bound <- min(q, if (require_centered) n - 1L else n)
  }
  list(rule = rule, zero_eps = tau, n = n, q = q,
       machine_epsilon = .Machine$double.eps, scale = s,
       rank_bound = rank_bound, centering = centering,
       require_centered = require_centered,
       fixed_across_permutations = TRUE,
       purpose = "Eligible component and tail-starting ranks only; full spectra/sums retained")
}

## ----------------------------------------------------------------------
## Omnibus, componentwise and complete-tail tests
## ----------------------------------------------------------------------

.rt_mc_p <- function(obs, sim) {
  # Same greater-tail rule as ade4::as.randtest. No rounding, deletion of
  # simulations, extra tie tolerance or zero-mask enters this calculation.
  if (length(obs) != 1L || !is.finite(obs) || !length(sim) || any(!is.finite(sim)))
    stop("Monte Carlo statistics must be finite and nonempty.")
  (1 + sum(sim >= obs)) / (length(sim) + 1)
}
.rt_omnibus <- function(obs, sims, alpha) {
  if (!requireNamespace("ade4", quietly = TRUE)) stop("Package 'ade4' is required.")
  # GLOBAL OMNIBUS: keep all eigenvalues, including small same-sign values.
  o <- c(positive = sum(obs[obs >= 0]), negative = sum(abs(obs[obs < 0])))
  S <- rbind(positive = apply(sims, 2L, function(v) sum(v[v >= 0])),
             negative = apply(sims, 2L, function(v) sum(abs(v[v < 0]))))
  tests <- lapply(seq_len(2L), function(j) {
    z <- ade4::as.randtest(sim = S[j, ], obs = unname(o[j]), alter = "greater", output = "full")
    if (!isTRUE(all.equal(as.numeric(z$pvalue), .rt_mc_p(o[j], S[j, ]),
                         tolerance = 0))) stop("ade4 p-value convention did not match the documented rule.")
    z
  })
  names(tests) <- names(o)
  raw <- vapply(tests, function(z) z$pvalue, numeric(1L))
  adjusted <- stats::p.adjust(raw, method = "holm")
  table <- data.frame(sign = names(o), statistic = unname(o), p_raw = unname(raw),
    p_cross_sign_Holm = unname(adjusted), reject_raw = unname(raw < alpha),
    reject_cross_sign_Holm = unname(adjusted < alpha), row.names = NULL)
  list(observed = o, simulated = S, tests = tests, table = table)
}
.rt_side_statistics <- function(obs, sims, omnibus) {
  q <- length(obs); B <- ncol(sims)
  out <- lapply(c("positive", "negative"), function(side) {
    sg <- if (side == "positive") 1 else -1
    side_values <- function(v) sort(pmax(sg * v, 0), decreasing = TRUE)
    o <- side_values(obs)
    S <- matrix(vapply(seq_len(B), function(b) side_values(sims[, b]),
                       numeric(q)), nrow = q, ncol = B)
    tail_sum <- function(v) rev(cumsum(rev(v)))
    Zo <- tail_sum(o)
    Zs <- matrix(vapply(seq_len(B), function(b) tail_sum(S[, b]),
                        numeric(q)), nrow = q, ncol = B)
    # First full tail is EXACTLY the existing omnibus statistic, including
    # its summation order. This also guarantees equal RAW p-values.
    Zo[1L] <- omnibus$observed[[side]]
    Zs[1L, ] <- omnibus$simulated[side, ]
    list(component_observed = o, component_permuted = S,
         tail_observed = Zo, tail_permuted = Zs)
  })
  names(out) <- c("positive", "negative")
  out
}
.rt_empty_component <- function() data.frame(
  eigen = numeric(), p_perm = numeric(), p_holm = numeric(),
  sign = character(), reject = logical(), eigen_index = integer(),
  rank = integer(), rank_within_sign = integer(), status = character())
.rt_empty_tail <- function() data.frame(
  i = integer(), Z_obs = numeric(), p_perm = numeric(), p_holm = numeric(),
  reject = logical(), sign = character(), eigen_index = integer(),
  rank = integer(), rank_within_sign = integer(), status = character())

# Complete-tail permutation tests with Holm (per sign).
# All tails include the remaining same-sign spectrum, including small values.
# This private helper now receives full side statistics and eligible indices.
.complete_tail_tests <- function(side_statistics, indices, side, alpha = 0.05) {
  r <- length(indices)
  if (!r) return(.rt_empty_tail())
  ranks <- seq_len(r)
  p_perm <- vapply(ranks, function(k)
    .rt_mc_p(side_statistics$tail_observed[k],
             side_statistics$tail_permuted[k, ]), numeric(1L))
  p_holm <- stats::p.adjust(p_perm, method = "holm")
  data.frame(i = ranks, Z_obs = side_statistics$tail_observed[ranks],
    p_perm = p_perm, p_holm = p_holm, reject = p_holm < alpha,
    sign = side, eigen_index = indices, rank = ranks,
    rank_within_sign = ranks, status = "computed", row.names = NULL)
}
.rt_rank_tables <- function(obs, sims, alpha, policy, requested, omnibus) {
  tau <- policy$zero_eps
  counts <- function(v) c(positive = sum(v > tau), negative = sum(v < -tau))
  observed_counts <- counts(obs)
  perm_counts <- matrix(vapply(seq_len(ncol(sims)), function(b) counts(sims[, b]),
                               numeric(2L)), nrow = 2L)
  rownames(perm_counts) <- c("positive", "negative")
  classification <- list(
    observed = data.frame(eigen_index = seq_along(obs), eigenvalue = obs,
      classification = ifelse(obs > tau, "positive",
        ifelse(obs < -tau, "negative", "numerical_zero")),
      eligible_rank = abs(obs) > tau),
    permutations = data.frame(permutation = seq_len(ncol(sims)),
      positive = perm_counts[1L, ], negative = perm_counts[2L, ],
      numerical_zero = length(obs) - colSums(perm_counts)))
  result <- list(per_eigen = .rt_empty_component(),
    complete_tail = list(positive = .rt_empty_tail(), negative = .rt_empty_tail()),
    statistics = NULL, classification = classification,
    status = list(state = "not_requested", available = FALSE,
      reason = "rank_tests=FALSE; not equivalent to nonsignificance",
      observed_counts = observed_counts, permutation_counts = perm_counts))
  if (!requested) return(result)
  exceeds <- sum(observed_counts) > policy$rank_bound ||
    any(colSums(perm_counts) > policy$rank_bound)
  stable <- all(colSums(abs(perm_counts - observed_counts)) == 0)
  if (exceeds || !stable) {
    result$status$state <- if (exceeds) "withheld_rank_bound" else "withheld_sign_counts"
    result$status$reason <- if (exceeds) {
      "Numerically nonzero count exceeds the verified rank bound; no forced truncation or tolerance tuning."
    } else {
      "Eligible sign counts vary across sampled permutations; rank diagnostics are withheld."
    }
    result$status$failing_permutations <- if (exceeds)
      which(colSums(perm_counts) > policy$rank_bound) else
      which(colSums(abs(perm_counts - observed_counts)) != 0)
    return(result)
  }
  result$status$state <- if (sum(observed_counts)) "computed" else "no_eligible_ranks"
  result$status$available <- TRUE
  result$status$reason <- "Eligible ranks passed numerical checks; this is not proof of inferential calibration."
  side_stats <- .rt_side_statistics(obs, sims, omnibus)
  per <- tails <- saved <- vector("list", 2L)
  names(per) <- names(tails) <- names(saved) <- c("positive", "negative")
  for (side in names(per)) {
    indices <- if (side == "positive") which(obs > tau) else rev(which(obs < -tau))
    ranks <- seq_along(indices)
    st <- side_stats[[side]]
    if (length(indices)) {
      p_perm <- vapply(ranks, function(k)
        .rt_mc_p(st$component_observed[k], st$component_permuted[k, ]), numeric(1L))
      p_holm <- stats::p.adjust(p_perm, method = "holm")
      # Per-eigen + Holm within sign: raw values are stored, not rounded.
      per[[side]] <- data.frame(eigen = obs[indices], p_perm = p_perm,
        p_holm = p_holm, sign = side, reject = p_holm < alpha,
        eigen_index = indices, rank = ranks, rank_within_sign = ranks,
        status = "computed", row.names = NULL)
    } else per[[side]] <- .rt_empty_component()
    tails[[side]] <- .complete_tail_tests(st, indices, side, alpha)
    if (length(ranks) && tails[[side]]$p_perm[1L] != omnibus$tests[[side]]$pvalue)
      stop("Internal error: first-tail raw p-value does not match the omnibus.")
    saved[[side]] <- list(component_observed = st$component_observed[ranks],
      component_permuted = st$component_permuted[ranks, , drop = FALSE],
      tail_observed = st$tail_observed[ranks],
      tail_permuted = st$tail_permuted[ranks, , drop = FALSE])
  }
  tab <- do.call(rbind, per)
  # Algebraic order is retained. Most-negative rank 1 appears last;
  # explicit eigen_index/rank fields prevent display-based re-indexing errors.
  tab <- tab[order(tab$eigen_index), , drop = FALSE]; rownames(tab) <- NULL
  result$per_eigen <- tab
  result$complete_tail <- tails
  result$statistics <- saved
  result
}

.rt_finish <- function(method, obs, sims, P, alpha, policy, rank_tests,
                        rank_failure, provenance) {
  omnibus <- .rt_omnibus(obs, sims, alpha)
  ranks <- .rt_rank_tables(obs, sims, alpha, policy, rank_tests, omnibus)
  out <- list(global_pos = omnibus$tests$positive, global_neg = omnibus$tests$negative,
    per_eigen = ranks$per_eigen, complete_tail = ranks$complete_tail,
    omnibus_table = omnibus$table, rank_status = ranks$status,
    observed_spectrum = obs, permutation_spectra = sims,
    permutation_indices = P, perms = P, zero_policy = policy,
    zero_classification = ranks$classification, rank_statistics = ranks$statistics,
    omnibus_statistics = list(observed = omnibus$observed, simulated = omnibus$simulated))
  out$families <- data.frame(sign = rep(c("positive", "negative"), each = 2L),
    diagnostic = rep(c("componentwise", "complete_tail"), 2L),
    eligible_count = rep(unname(ranks$status$observed_counts), each = 2L),
    computed = ranks$status$available,
    adjustment = "Holm separately within each sign and diagnostic")
  out$summary <- do.call(rbind, lapply(c("positive", "negative"), function(side)
    data.frame(method = method, sign = side, rank_status = ranks$status$state,
      eligible_ranks = unname(ranks$status$observed_counts[side]),
      rejected_components = if (ranks$status$available)
        sum(out$per_eigen$reject[out$per_eigen$sign == side]) else NA_integer_,
      rejected_tails = if (ranks$status$available)
        sum(out$complete_tail[[side]]$reject) else NA_integer_)))
  provenance$sessionInfo <- utils::sessionInfo()
  provenance$ade4_version <- as.character(utils::packageVersion("ade4"))
  provenance$permutation_orientation <- "n x B; column b maps original rows to fixed locations"
  provenance$pvalue_rule <- "(1 + sum(sim >= obs))/(B + 1); no extra tie tolerance"
  provenance$inference_scope <- "Specified row-randomisation diagnostics; not population partial-rank tests"
  out$provenance <- provenance
  if (rank_tests && !ranks$status$available) {
    msg <- paste0(method, ": ", ranks$status$reason,
      " Omnibus and unrounded spectra are retained. Do not report unavailable ranks as 'none'.")
    if (rank_failure == "stop") {
      # The full result can be recovered by a status-aware tryCatch handler:
      # tryCatch(test_call, randtests_rank_error = function(e) e$result)
      stop(structure(list(message = msg, call = NULL, result = out),
        class = c("randtests_rank_error", "error", "condition")))
    }
    warning(msg, call. = FALSE)
  }
  out
}

## ----------------------------------------------------------------------
## Functional / Multivariate FPCA randomisation test (mfasPCA)
## ----------------------------------------------------------------------
# The reported application uses use_fast = TRUE: the fitted representation
# is held fixed and entire regional score rows are permuted.
# The retained refit option is not used in the reported application and
# defines a different randomisation procedure. use_rspec is a legacy
# compatibility argument; both signs require the complete base eigen spectrum.
# Numerical zero_eps controls eligible ranks only, not full-spectrum sums.
# J: full preliminary feature dimension; a truncated fit is rejected.
# observed_fit: optionally reuse the exact fitted object (fast path only).
# Its consistency with the supplied XS/fitting specification is the caller's
# responsibility; this routine checks dimensions, weights and the eigenkernel.
fspca_randtest <- function(XS, W, J, nperm = 199, alpha = 0.05,
                           use_fast = TRUE, zero_eps = 1e-12, use_rspec = TRUE,
                           perms = NULL, seed = NULL, rank_tests = TRUE,
                           rank_failure = c("stop", "return"), observed_fit = NULL) {
  .rt_controls(alpha, rank_tests)
  .rt_flag(use_fast, "use_fast"); .rt_flag(use_rspec, "use_rspec")
  .rt_scalar(J, "J", 1, .Machine$integer.max, TRUE)
  .rt_scalar(zero_eps, "zero_eps", 0)
  rank_failure <- match.arg(rank_failure)
  nR <- .rt_validate_XS(XS)
  region_ids <- rownames(XS[[1L]]@X)
  W <- .rt_weights(W, nR, region_ids)
  info <- .rt_permutation_input(perms, nR, nperm, missing(nperm), seed, region_ids)
  entry_rng <- .rt_rng()
  if (!is.null(seed)) set.seed(seed)
  message("Running fspca_randtest() with ", info$B, " permutations...",
          if (use_fast) " [FAST, fixed features; full spectrum]" else " [REFIT; full spectrum]")
  if (use_rspec) message("use_rspec is retained for compatibility; using a complete base::eigen spectrum.")
  if (!use_fast && !is.null(observed_fit))
    stop("observed_fit reuse is supported only for the fixed-feature fast path.")
  # Fit once, unless a fitted representation is supplied.
  CM_obs <- if (is.null(observed_fit)) mfasPCA(XS, W, J = J, fit = TRUE) else observed_fit
  X_used <- .discover_X_used(CM_obs)
  W_used <- .discover_W_used(CM_obs, W)
  if (nrow(X_used) != nR) stop("Fitted features have the wrong number of regions.")
  q <- ncol(X_used)
  fitted_obs <- .rt_spectrum(CM_obs$values, q, "Observed mfasPCA spectrum")
  policy <- .rt_zero_policy(X_used, W_used, "mfasPCA", zero_eps)
  reference <- .get_lambda_Z(X_used, W_used, q, use_rspec = FALSE)
  if (!.rt_close(fitted_obs, reference, scale = policy$scale$scale))
    stop("Observed eigenvalues do not match the fitted X' W_used X kernel.")
  # In the fast branch, evaluate observation and permutations with the SAME
  # matrix-product/eigensolver path. This avoids treating an identity
  # permutation differently solely because CM$values used a different
  # floating-point path. The fitted object is unchanged and fitted_obs is
  # saved separately. Last-bit differences from CM$values may therefore occur.
  # In the refit branch, keep the unchanged fitter's spectral path on both sides.
  obs <- if (use_fast) reference else fitted_obs
  # Use the actual retained preliminary dimension after fitting.
  before_permutations <- .rt_rng()
  P <- if (is.null(info$perms)) matrix(NA_integer_, nR, info$B) else info$perms
  sims <- matrix(NA_real_, q, info$B)
  for (b in seq_len(info$B)) {
    # Draw one regional permutation, or reuse a supplied column of indices.
    idx <- if (is.null(info$perms)) sample.int(nR) else P[, b]
    if (!.rt_valid_index(idx, nR)) stop("Invalid permutation returned at iteration ", b, ".")
    P[, b] <- idx
    if (use_fast) {
      Xp <- X_used[idx, , drop = FALSE]
      sims[, b] <- .get_lambda_Z(Xp, W_used, q, use_rspec = FALSE)
    } else {
      XSp <- XS
      for (j in seq_along(XSp)) XSp[[j]]@X <- XS[[j]]@X[idx, , drop = FALSE]
      fit_b <- mfasPCA(XSp, W, J = q, fit = TRUE)
      X_b <- .discover_X_used(fit_b)
      if (ncol(X_b) != q)
        stop("Refitting changed the preliminary dimension at permutation ", b,
             "; no truncated spectrum or cross-dimension padding was substituted.")
      G_b <- .discover_W_used(fit_b, W)
      ev_b <- .rt_spectrum(fit_b$values, q, paste("Refit spectrum", b))
      if (!.rt_close(ev_b, .get_lambda_Z(X_b, G_b, q, FALSE),
                     scale = .rt_kernel_scale(X_b, G_b)$scale))
        stop("Refit eigenvalues do not match their complete feature kernel.")
      sims[, b] <- ev_b
    }
    .rt_spectrum(sims[, b], q, paste("Permutation spectrum", b))
  }
  rownames(P) <- region_ids
  provenance <- list(method = "mfasPCA", call = match.call(),
    permutation_origin = info$origin, supplied_seed = seed,
    rng_entry = entry_rng, rng_before_permutations = before_permutations,
    rng_after_permutations = .rt_rng(), feature_matrix = X_used,
    W_input = W, W_used = W_used, observed_fit = CM_obs,
    observed_fit_reused = !is.null(observed_fit), requested_J = J, full_dimension = q,
    fitted_observed_spectrum = fitted_obs,
    observed_inference_spectrum_source = if (use_fast) {
      "same fixed-feature kernel routine as every permutation; fitted values preserved separately"
    } else {
      "unchanged functional refit routine"
    },
    use_fast = use_fast, use_rspec_requested = use_rspec, use_rspec_used = FALSE)
  result <- .rt_finish("mfasPCA", obs, sims, P, alpha, policy, rank_tests,
                       rank_failure, provenance)
  result$fitted_observed_spectrum <- fitted_obs
  message("fspca_randtest() completed.\n")
  result
}

## ----------------------------------------------------------------------
## STPCA randomisation test -- original matrix_Moran() unchanged
## ----------------------------------------------------------------------
# A: regional rows x Fourier-coefficient columns, ALREADY centred in the
# original workflow. This routine verifies centring by default, never applies it.
# K: complete coefficient-space dimension, NOT the per-variable Fourier size.
# Numerical zeros are excluded from eligible ranks, not from the fitted matrix.
stpca_randtest <- function(A, W, K, nperm = 199, alpha = 0.05,
                           perms = NULL, seed = NULL, rank_tests = TRUE,
                           rank_failure = c("stop", "return"), require_centered = TRUE) {
  .rt_controls(alpha, rank_tests); .rt_flag(require_centered, "require_centered")
  rank_failure <- match.arg(rank_failure)
  A <- .rt_matrix(A, "A")
  nR <- nrow(A); q <- ncol(A)
  if (nR < 2L) stop("At least two regions are required.")
  .rt_scalar(K, "K", 1, .Machine$integer.max, TRUE)
  if (K != q) stop("STPCA full-spectrum inference requires K = ncol(A), not K = 15.")
  W <- .rt_weights(W, nR, rownames(A))
  G <- .rt_processed_W(W)
  policy <- .rt_zero_policy(A, G, "STPCA", require_centered = require_centered)
  if (!exists("matrix_Moran", mode = "function", inherits = TRUE))
    stop("Source the original STPCA.R before calling stpca_randtest().")
  original_matrix_Moran <- get("matrix_Moran", mode = "function", inherits = TRUE)
  info <- .rt_permutation_input(perms, nR, nperm, missing(nperm), seed, rownames(A))
  entry_rng <- .rt_rng()
  if (!is.null(seed)) set.seed(seed)
  message("Running stpca_randtest() with ", info$B, " permutations... [full spectrum]")
  get_lambda <- function(M) {
    # The ORIGINAL author's operation is called, not replaced or redefined.
    C <- original_matrix_Moran(M, W)
    C <- .rt_matrix(C, "matrix_Moran result")
    if (!identical(dim(C), c(q, q)) ||
        !.rt_close(C, crossprod(M, G %*% M), scale = policy$scale$scale) ||
        !.rt_close(C, t(C), scale = policy$scale$scale))
      stop("Original matrix_Moran output does not match the expected symmetric kernel.")
    # Keep the original symmetric eigen call (including only.values=FALSE),
    # to avoid an unnecessary change of computational path in STPCA.
    .rt_spectrum(base::eigen(C, symmetric = TRUE)$values, q, "STPCA spectrum")
  }
  obs <- get_lambda(A)
  before_permutations <- .rt_rng()
  P <- if (is.null(info$perms)) matrix(NA_integer_, nR, info$B) else info$perms
  sims <- matrix(NA_real_, q, info$B)
  for (b in seq_len(info$B)) {
    # Preserve the original draw expression/RNG order when no indices supplied.
    idx <- if (is.null(info$perms)) sample(seq_len(nR)) else P[, b]
    if (!.rt_valid_index(idx, nR)) stop("Invalid permutation at iteration ", b, ".")
    P[, b] <- idx
    sims[, b] <- get_lambda(A[idx, , drop = FALSE])
  }
  rownames(P) <- rownames(A)
  provenance <- list(method = "STPCA", call = match.call(),
    permutation_origin = info$origin, supplied_seed = seed,
    rng_entry = entry_rng, rng_before_permutations = before_permutations,
    rng_after_permutations = .rt_rng(), feature_matrix = A, W_input = W, W_used = G,
    requested_K = K, full_dimension = q, require_centered = require_centered,
    centering_performed_here = FALSE)
  result <- .rt_finish("STPCA", obs, sims, P, alpha, policy, rank_tests,
                       rank_failure, provenance)
  message("stpca_randtest() completed.\n")
  result
}
