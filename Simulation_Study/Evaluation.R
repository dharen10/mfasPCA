# Evaluation of the fitted spatial components and functional representations.
# Recovery uses the known generating factors; functional Moran errors compare
# the complete fitted preliminary representation with the centred latent oracle.


# Names of the replicate-level measures.
e4e_metric_names <- function() c("k_smooth", "p", "R_pos1", "R_neg1", "cosG", "winG", "cosL", "winL",
  "Jpos_99", "Jneg_99", "Jpos_test", "Jneg_test", "Rpos_J99", "Rneg_J99", "Rpos_Jtest", "Rneg_Jtest",
  "rej_pos", "rej_neg", "mvRMSE_paper", "mvSign_paper", "bvRMSE_paper",
  "mvRMSE_centred", "mvSign_centred", "bvRMSE_centred")


# Squared projection of the centred factor onto the centred score span (QR).
e4e_recovery <- function(S, target) {
  S <- as.matrix(S)
  if (!ncol(S)) return(0)
  S <- scale(S, scale = FALSE); q <- target - mean(target)
  if (sum(q^2) == 0) return(NA_real_)
  q <- q / sqrt(sum(q^2)); qrS <- qr(S)
  Q <- qr.Q(qrS)[, seq_len(qrS$rank), drop = FALSE]
  sum(crossprod(Q, q)^2)
}


# Construct the variable-specific loading functions from the spatial eigenvector.
e4e_loading <- function(fit, k) {
  u <- split(fit$vectors[, k], rep(seq_along(fit$blocks), fit$blocks))
  Map(function(v, B) as.numeric(B %*% v), u, fit$efun)
}


# Multivariate loading cosine and within-window energy using grid averages.
e4e_loading_metrics <- function(phi, g, win) {
  ip <- sum(mapply(function(f, h) mean(f * h), phi, g))
  nf <- sum(vapply(phi, function(f) mean(f^2), 0))
  ng <- sum(vapply(g, function(h) mean(h^2), 0))
  c(cos = abs(ip) / sqrt(nf * ng), win = sum(vapply(phi, function(f) mean(f^2 * win), 0)) / nf)
}


# Smallest component count strictly exceeding the same-sign spectral share.
e4e_share <- function(v, eta = 0.99) {
  v <- sort(v[v > 0], decreasing = TRUE)
  if (!length(v)) return(0L)
  min(which(cumsum(v) / sum(v) > eta))
}


# Within-sign cumulative spectral percentages, using the full fitted spectrum.
e4e_cpve <- function(values) {
  if (!is.numeric(values) || any(!is.finite(values))) stop("Invalid complete fitted spectrum")
  out <- lapply(c(1, -1), function(sg) {
    v <- sort((sg * values)[sg * values > 0], decreasing = TRUE)
    list(total = sum(v), count = length(v), status = if (length(v)) "available" else "empty_sign",
         curve = data.frame(rank = seq_along(v), magnitude = v,
                            share = cumsum(v) / sum(v), percent = 100 * cumsum(v) / sum(v)))
  })
  setNames(out, c("positive", "negative"))
}


# Evaluate CPVE at a requested component budget; unavailable budgets are NA.
e4e_cpve_at <- function(side, budgets) {
  value <- vapply(budgets, function(k) {
    if (!length(k) || is.na(k) || !is.finite(k) || k < 0 || k != as.integer(k) || !side$count || k > side$count)
      return(NA_real_)
    if (k == 0) 0 else side$curve$percent[k]
  }, 0)
  reason <- vapply(seq_along(budgets), function(i) {
    if (!side$count) "empty_sign" else if (is.na(value[i])) "unavailable_budget" else "available"
  }, "")
  data.frame(budget = budgets, percent = value, status = reason)
}


# Collect accuracy measures, spectral summaries and the original selection results.
e4e_evaluate <- function(fit, dat, perm, moran, eta = 0.99) {
  p <- length(fit$values)
  J99 <- c(e4e_share(fit$values, eta), e4e_share(-fit$values, eta))
  Jt <- unname(perm$legacy$J_test)
  ipos <- which(fit$values > 0); ineg <- rev(which(fit$values < 0))
  rec <- function(J, idx, target) {
    if (J == 0) return(0)
    if (J > length(idx)) return(NA_real_)
    e4e_recovery(fit$C %*% fit$vectors[, idx[seq_len(J)], drop = FALSE], target)
  }
  v <- c(k_smooth = mean(fit$ksmooth), p = sum(fit$blocks),
    R_pos1 = e4e_recovery(fit$C %*% fit$vectors[, 1], dat$ZG),
    R_neg1 = e4e_recovery(fit$C %*% fit$vectors[, p], dat$ZL),
    setNames(e4e_loading_metrics(e4e_loading(fit, 1), dat$gG, dat$sh$winG), c("cosG", "winG")),
    setNames(e4e_loading_metrics(e4e_loading(fit, p), dat$gL, dat$sh$winL), c("cosL", "winL")),
    Jpos_99 = J99[1], Jneg_99 = J99[2], Jpos_test = Jt[1], Jneg_test = Jt[2],
    Rpos_J99 = rec(J99[1], ipos, dat$ZG), Rneg_J99 = rec(J99[2], ineg, dat$ZL),
    Rpos_Jtest = rec(Jt[1], ipos, dat$ZG), Rneg_Jtest = rec(Jt[2], ineg, dat$ZL),
    rej_pos = perm$legacy$omnibus$reject[1], rej_neg = perm$legacy$omnibus$reject[2], moran$metrics)
  metrics <- setNames(rep(NA_real_, length(e4e_metric_names())), e4e_metric_names())
  metrics[names(v)] <- v
  cpve <- e4e_cpve(fit$values)
  selected_cpve <- lapply(1:2, function(s) {
    z <- e4e_cpve_at(cpve[[s]], c(1, 2, J99[s], Jt[s]))
    z$rule <- c("first", "first_two", "original_J99", "legacy_Jtest"); z
  })
  names(selected_cpve) <- names(cpve)
  list(metrics = metrics, cpve = cpve, selected_cpve = selected_cpve,
       selection = list(J99 = J99, J_test_legacy = Jt, eta = eta),
       status = setNames(ifelse(is.finite(metrics), "available",
         ifelse(grepl("centred$", names(metrics)) & !startsWith(fit$method, "mfasPCA"),
                "not_applicable", "undefined")), names(metrics)))
}


# Reconstruct each variable using all retained preliminary coordinates.
e4m_reconstruct <- function(fit) {
  indices <- split(seq_len(ncol(fit$C)), rep(seq_along(fit$blocks), fit$blocks))
  Map(function(ix, B) fit$C[, ix, drop = FALSE] %*% t(B), indices, fit$efun)
}


# Compute multivariate and ordered bivariate Moran profiles on a common grid.
# Regional centring is a diagnostic operation, not part of spatial eigenanalysis.
e4m_curves <- function(R, W_row, pair = c(2L, 3L), centre = TRUE) {
  if (length(R) < 1L || any(vapply(R, function(M) !is.matrix(M) ||
    !identical(dim(M), dim(R[[1]])) || any(!is.finite(M)), logical(1))) ||
    !identical(dim(W_row), c(nrow(R[[1]]), nrow(R[[1]])))) stop("Moran dimensions/data invalid")
  if (!is.numeric(pair) || length(pair) != 2L || any(!is.finite(pair)) ||
      any(pair != trunc(pair)) || any(pair < 1L | pair > length(R))) {
    stop("pair must contain two valid variable indices in the requested order")
  }
  if (!is.logical(centre) || length(centre) != 1L || is.na(centre)) {
    stop("centre must be TRUE or FALSE")
  }
  if (centre) R <- lapply(R, function(M) sweep(M, 2, colMeans(M)))
  num <- Reduce(`+`, lapply(R, function(M) colSums(M * (W_row %*% M))))
  den <- Reduce(`+`, lapply(R, function(M) colSums(M^2)))
  mv <- num / den
  x <- R[[pair[1L]]]
  y <- R[[pair[2L]]]
  bv <- colSums(x * (W_row %*% y)) / sqrt(colSums(x^2) * colSums(y^2))
  list(mv = mv, bv = bv, undefined_mv = which(!is.finite(mv)), undefined_bv = which(!is.finite(bv)))
}


# Compare fitted and oracle Moran profiles using the same centring convention.
e4m_evaluate <- function(fit, dat, design, keep_reconstruction = FALSE,
                         pair = c(2L, 3L), centre = TRUE) {
  R <- e4m_reconstruct(fit)
  variants <- if (startsWith(fit$method, "mfasPCA"))
    list(paper = R, centred = lapply(R, function(M) sweep(M, 2, colMeans(M)))) else list(paper = R)
  oracle <- e4m_curves(dat$L, design$W_row, pair = pair, centre = centre)
  if ("centred" %in% names(variants)) {
    centred_fit <- e4m_curves(variants$centred, design$W_row, pair = pair, centre = FALSE)
    paper_fit <- if (centre) centred_fit else
      e4m_curves(R, design$W_row, pair = pair, centre = FALSE)
    curves <- list(paper = paper_fit, centred = centred_fit)
  } else {
    curves <- list(paper = e4m_curves(R, design$W_row, pair = pair, centre = centre))
  }
  metrics <- unlist(lapply(names(curves), function(v) {
    z <- curves[[v]]
    setNames(c(sqrt(mean((z$mv - oracle$mv)^2)), mean(sign(z$mv) == sign(oracle$mv)),
               sqrt(mean((z$bv - oracle$bv)^2))), paste0(c("mvRMSE_", "mvSign_", "bvRMSE_"), v))
  }))
  list(t = dat$t, oracle = oracle, variants = curves, metrics = metrics,
       reconstruction = if (keep_reconstruction) variants else NULL)
}


# Combine nonempty result tables.
e4u_bind <- function(x) {
  x <- Filter(function(z) is.data.frame(z) && nrow(z), x)
  if (!length(x)) return(data.frame())
  z <- do.call(rbind, x); rownames(z) <- NULL; z
}


# Common component budgets and numerical tolerances for the fasPCA comparison.
e4u_controls <- function() list(budgets = c(1L, 2L, 3L, 5L), primary_budget = 1L,
  validation_tolerance = 1e-8, tie_epsilon_multiplier = 64)


# Check numerical agreement, allowing a scale-dependent tolerance.
e4u_difference <- function(a, b, tolerance = 1e-8) {
  same_dim <- identical(dim(a), dim(b)) && length(a) == length(b)
  if (!same_dim || any(!is.finite(a)) || any(!is.finite(b)))
    return(list(exact = FALSE, max_abs = Inf, relative = Inf, passed = FALSE))
  delta <- if (length(a)) max(abs(a - b)) else 0
  scale <- if (length(b)) max(abs(b)) else 0
  list(exact = identical(a, b), max_abs = delta,
       relative = delta / max(scale, .Machine$double.eps),
       passed = delta <= tolerance * max(1, scale))
}


# Compare preliminary fits allowing a common orthogonal rotation.
e4u_compare_block <- function(C, Phi, reference, weights, tolerance = 1e-8) {
  B <- t(reference$functions@X); D <- reference$scores
  if (!identical(dim(Phi), dim(B)) || !identical(dim(C), dim(D)))
    return(list(passed = FALSE, reason = "preliminary_dimensions_differ"))
  rotation <- crossprod(Phi, weights * B)
  checks <- list(basis = e4u_difference(Phi %*% rotation, B, tolerance),
    scores = e4u_difference(C %*% rotation, D, tolerance),
    orthogonality = e4u_difference(crossprod(rotation), diag(ncol(Phi)), tolerance),
    reconstruction = e4u_difference(C %*% t(Phi), D %*% t(B), tolerance))
  list(passed = all(vapply(checks, `[[`, logical(1), "passed")), checks = checks,
       direct_scores_exact = identical(C, D), direct_basis_exact = identical(Phi, B))
}


# The matched fasPCA comparator uses the joint fit's preliminary blocks.
# Set force = TRUE to check them against an independent PACE_S refit.
e4u_preliminary_check <- function(joint, dat, design, helper, tolerance = 1e-8,
                                 force = FALSE) {
  if (!identical(joint$method, "mfasPCA_k15") || any(joint$ksmooth != 15) ||
      length(joint$blocks) != length(dat$Y) || sum(joint$blocks) != ncol(joint$C))
    stop("Matched comparator requires the unchanged mfasPCA_k15 representation")
  if (!identical(joint$W_sym, design$W_sym))
    stop("The joint fit and variable-wise comparison must use the same weights")

  if (!force) return(list(passed = TRUE, refit_checked = FALSE,
                          use = "shared_preliminary_blocks", dimensions = joint$blocks))

  ix <- split(seq_len(ncol(joint$C)), rep(seq_along(joint$blocks), joint$blocks))
  checks <- lapply(seq_along(dat$Y), function(j) {
    ref <- helper$PACE_S(funData::funData(argvals = dat$t, X = dat$Y[[j]]),
      design$W_sym, predData = NULL, nbasis = 15, pve = 0.99,
      npc = joint$blocks[j], makePD = FALSE, cov.weight.type = "none")
    e4u_compare_block(joint$C[, ix[[j]], drop = FALSE], joint$efun[[j]], ref,
                     helper$.intWeights_trap(dat$t), tolerance)
  })
  z <- list(passed = all(vapply(checks, `[[`, logical(1), "passed")), checks = checks,
    tolerance = tolerance, originating_dimensions = joint$blocks,
    refit_checked = TRUE, use = "independent_refit")
  if (!z$passed) {
    condition <- structure(list(message = "Matched preliminary block validation failed; original methods retained",
      call = NULL, validation = z), class = c("e4u_validation_error", "error", "condition"))
    stop(condition)
  }
  z
}


# Perform the separate spatial eigenanalysis for each variable.
e4u_fit <- function(joint, dat, design, helper, controls = e4u_controls(), force = FALSE) {
  check <- e4u_preliminary_check(joint, dat, design, helper,
                                controls$validation_tolerance, force)
  ix <- split(seq_len(ncol(joint$C)), rep(seq_along(joint$blocks), joint$blocks))
  fits <- lapply(seq_along(ix), function(j) {
    C <- joint$C[, ix[[j]], drop = FALSE]; Phi <- joint$efun[[j]]
    Z <- t(C) %*% design$W_sym %*% C
    e <- eigen(Z); U <- matrix(Re(e$vectors), nrow = ncol(C))
    scores <- C %*% U; loadings <- Phi %*% U
    reconstruction <- scores %*% t(loadings)
    identity <- e4u_difference(reconstruction, C %*% t(Phi), controls$validation_tolerance)
    orthogonal <- e4u_difference(crossprod(U), diag(ncol(C)), controls$validation_tolerance)
    residual <- e4u_difference(Z %*% U, sweep(U, 2, Re(e$values), "*"), controls$validation_tolerance)
    if (!identity$passed || !orthogonal$passed || !residual$passed)
      stop("Univariate spatial eigendecomposition/reconstruction validation failed for variable ", j)
    list(variable = j, values = Re(e$values), vectors = U, C = C, efun = Phi,
      scores = scores, loadings = loadings, reconstruction = reconstruction,
      validation = list(reconstruction = identity, orthogonality = orthogonal, eigen_residual = residual))
  })
  list(fits = fits, preliminary_validation = check)
}


# Select by native signed eigenvalue magnitude, never by recovery.
# Record ties at the selection boundary.
e4u_select <- function(pool, sign, budget, tie_epsilon_multiplier = 64) {
  if (!sign %in% c("positive", "negative") || length(budget) != 1L ||
      !is.finite(budget) || budget < 0 || budget != as.integer(budget)) stop("Invalid recovery budget/sign")
  if (any(!is.finite(pool$value))) stop("Nonfinite native spatial eigenvalues")
  sg <- if (sign == "positive") 1 else -1
  candidates <- which(sg * pool$value > 0)
  order_index <- candidates[order(-sg * pool$value[candidates], pool$variable[candidates],
                                    pool$component[candidates], method = "radix")]
  k <- min(as.integer(budget), length(order_index)); selected <- head(order_index, k)
  scale <- if (nrow(pool)) max(abs(pool$value)) else 0
  tie_tol <- tie_epsilon_multiplier * .Machine$double.eps * scale
  boundary_tied <- k > 0L && k < length(order_index) &&
    abs(pool$value[order_index[k]] - pool$value[order_index[k + 1L]]) <= tie_tol
  omitted <- setdiff(order_index, selected)
  split_eigenspace <- any(vapply(selected, function(i) any(
    pool$variable[omitted] == pool$variable[i] &
    abs(pool$value[omitted] - pool$value[i]) <= tie_tol), logical(1)))
  list(indices = selected, requested = as.integer(budget), actual = k,
    available_count = length(order_index), sign_available = length(order_index) > 0L,
    boundary_tied = boundary_tied, split_eigenspace = split_eigenspace, tie_tolerance = tie_tol,
    selected = pool[selected, , drop = FALSE],
    status = if (!length(order_index)) "absent_sign" else if (k < budget) "fewer_than_requested" else "available")
}


# Rank-aware projection recovery (SVD) for common-budget comparisons.
e4u_recovery <- function(S, target) {
  S <- as.matrix(S)
  if (nrow(S) != length(target) || any(!is.finite(S)) || any(!is.finite(target)))
    stop("Invalid recovery inputs")
  q <- target - mean(target); energy <- sum(q^2)
  if (!is.finite(energy) || energy <= 0)
    return(list(recovery = NA_real_, rank = NA_integer_, tolerance = NA_real_, status = "undefined_target"))
  if (!ncol(S)) return(list(recovery = 0, rank = 0L, tolerance = 0, status = "zero_span"))
  H <- sweep(S, 2, colMeans(S)); z <- svd(H, nv = 0)
  tol <- max(dim(H)) * .Machine$double.eps * if (length(z$d)) z$d[1] else 0
  rank <- sum(z$d > tol)
  value <- if (rank) sum(crossprod(z$u[, seq_len(rank), drop = FALSE], q / sqrt(energy))^2) else 0
  if (!is.finite(value) || value < -1e-10 || value > 1 + 1e-10) stop("Projection recovery is outside numerical bounds")
  list(recovery = value, rank = as.integer(rank), tolerance = tol,
       status = if (rank) "available" else "zero_span")
}


# Record recovery and realised rank for a selected score span.
e4u_row <- function(method, rule, sign, budget, pool, scores, target, controls, variable = NA_integer_) {
  sel <- e4u_select(pool, sign, budget, controls$tie_epsilon_multiplier)
  rec <- e4u_recovery(scores[, sel$indices, drop = FALSE], target)
  data.frame(method = method, rule = rule, sign = sign,
    target = if (sign == "positive") "ZG" else "ZL", budget = as.integer(budget), variable = variable,
    requested_components = sel$requested, actual_components = sel$actual,
    available_components = sel$available_count, numerical_rank = rec$rank, rank_tolerance = rec$tolerance,
    recovery = rec$recovery, sign_available = sel$sign_available, fit_status = "success",
    selection_status = sel$status, recovery_status = rec$status,
    boundary_tied = sel$boundary_tied, split_eigenspace = sel$split_eigenspace,
    tie_tolerance = sel$tie_tolerance,
    selected_variables = paste(sel$selected$variable, collapse = ";"),
    selected_components = paste(sel$selected$component, collapse = ";"), stringsAsFactors = FALSE)
}


# Evaluate all five multivariate fits at common requested budgets.
e4u_existing <- function(fits, dat, controls = e4u_controls()) {
  e4u_bind(lapply(names(fits), function(method) {
    f <- fits[[method]]
    pool <- data.frame(variable = 0L, component = seq_along(f$values), value = f$values)
    scores <- f$C %*% f$vectors
    e4u_bind(lapply(c("positive", "negative"), function(sign)
      e4u_bind(lapply(controls$budgets, function(k) e4u_row(method, "total_budget", sign, k,
        pool, scores, if (sign == "positive") dat$ZG else dat$ZL, controls)))))
  }))
}


# Keep failed fits distinct from absent signs or zero score spans.
e4u_failed_rows <- function(dat, controls, method = "fasPCA_variablewise") {
  pool <- data.frame(variable = integer(), component = integer(), value = numeric())
  scores <- matrix(numeric(), length(dat$ZG), 0)
  z <- e4u_bind(lapply(c("positive", "negative"), function(sign)
    e4u_bind(lapply(controls$budgets, function(k) e4u_row(method, "total_budget", sign, k,
      pool, scores, if (sign == "positive") dat$ZG else dat$ZL, controls)))))
  z$recovery <- NA_real_; z$numerical_rank <- NA_integer_; z$rank_tolerance <- NA_real_
  z$actual_components <- z$available_components <- NA_integer_
  z$sign_available <- NA; z$fit_status <- "failed"; z$selection_status <- z$recovery_status <- "fit_failed"
  z$boundary_tied <- z$split_eigenspace <- NA; z
}


# Compare the joint and separate analyses at equal budgets and using
# the collection of leading variable-wise scores.
e4u_run <- function(fits, dat, design, helper, controls = e4u_controls(), force = FALSE) {
  warnings <- character()
  existing <- tryCatch(e4u_existing(fits, dat, controls), error = function(e) e)
  answer <- list(schema = "experiment4_univariate_v1", controls = controls,
    label = "Variable-wise d=1 analysis using the joint fit's preliminary blocks",
    existing_status = if (inherits(existing, "error")) "failed" else "success",
    common_recovery = if (inherits(existing, "error")) data.frame() else existing)
  if (inherits(existing, "error")) answer$existing_error <- conditionMessage(existing)
  result <- tryCatch(withCallingHandlers({
    joint <- fits$mfasPCA_k15
    uf <- e4u_fit(joint, dat, design, helper, controls, force)
    pool <- e4u_bind(lapply(uf$fits, function(f)
      data.frame(variable = f$variable, component = seq_along(f$values), value = f$values)))
    scores <- do.call(cbind, lapply(uf$fits, `[[`, "scores"))
    pooled <- individual <- natural <- allocations <- list()
    for (sign in c("positive", "negative")) {
      target <- if (sign == "positive") dat$ZG else dat$ZL
      for (k in controls$budgets) {
        pooled[[length(pooled) + 1L]] <- e4u_row("fasPCA_variablewise", "total_budget", sign, k,
          pool, scores, target, controls)
        sel <- e4u_select(pool, sign, k, controls$tie_epsilon_multiplier)
        if (nrow(sel$selected)) allocations[[length(allocations) + 1L]] <-
          data.frame(sign = sign, budget = k, sel$selected)
      }
      selected <- integer(); ties <- splits <- logical()
      for (f in uf$fits) {
        ix <- which(pool$variable == f$variable); p <- pool[ix, , drop = FALSE]
        one <- e4u_select(p, sign, 1L, controls$tie_epsilon_multiplier)
        individual[[length(individual) + 1L]] <- e4u_row("fasPCA_variablewise", "individual_variable",
          sign, 1L, p, f$scores, target, controls, f$variable)
        selected <- c(selected, ix[one$indices]); ties <- c(ties, one$boundary_tied); splits <- c(splits, one$split_eigenspace)
      }
      rec <- e4u_recovery(scores[, selected, drop = FALSE], target)
      natural[[length(natural) + 1L]] <- data.frame(sign = sign, target = if (sign == "positive") "ZG" else "ZL",
        requested_components = length(uf$fits), actual_components = length(selected), numerical_rank = rec$rank,
        rank_tolerance = rec$tolerance, recovery = rec$recovery, sign_available = length(selected) > 0,
        fit_status = "success", boundary_tied = any(ties), split_eigenspace = any(splits),
        selected_variables = paste(pool$variable[selected], collapse = ";"),
        selected_components = paste(pool$component[selected], collapse = ";"))
    }
    full_joint <- e4m_reconstruct(joint)
    full_separate <- lapply(uf$fits, `[[`, "reconstruction")
    curves_joint <- e4m_curves(full_joint, design$W_row)
    curves_separate <- e4m_curves(full_separate, design$W_row)
    curve_check <- lapply(c("mv", "bv"), function(type) {
      a <- curves_joint[[type]]; b <- curves_separate[[type]]
      if (!identical(is.finite(a), is.finite(b))) return(list(passed = FALSE, reason = "different_undefined_points"))
      e4u_difference(a[is.finite(a)], b[is.finite(b)], controls$validation_tolerance)
    }); names(curve_check) <- c("mv", "bv")
    if (!all(vapply(curve_check, `[[`, logical(1), "passed"))) stop("Full-representation joint/separate Moran identity failed")
    preliminary <- e4u_bind(lapply(seq_along(joint$blocks), function(j) {
      v <- joint$univariate[[j]]$values
      data.frame(variable = j, p_j = joint$blocks[j], smoothing_dimension = joint$ksmooth[j],
        smallest_retained = min(v), count_at_or_below_1e_minus12 = sum(v <= 1e-12),
        sigma2 = joint$univariate[[j]]$sigma2)
    }))
    list(status = "success", pooled = e4u_bind(pooled), individual = e4u_bind(individual),
      natural = e4u_bind(natural), spectra = pool, allocations = e4u_bind(allocations), preliminary = preliminary,
      preliminary_values = lapply(joint$univariate, `[[`, "values"),
      validation = list(preliminary = uf$preliminary_validation,
        spatial = lapply(uf$fits, `[[`, "validation"), full_moran_identity = curve_check))
  }, warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") }),
    error = function(e) list(status = "failed", error = conditionMessage(e), validation = e$validation,
                             pooled = e4u_failed_rows(dat, controls)))
  answer$common_recovery <- e4u_bind(list(answer$common_recovery, result$pooled))
  result$pooled <- NULL
  answer$comparator <- result; answer$warnings <- warnings
  answer$status <- if (answer$existing_status == "success" && result$status == "success") "success" else "failed"
  answer
}
