# Centred bivariate and multivariate functional Moran's I.
# All twelve indicators enter the multivariate index. The ordered bivariate
# pair is population density (1) and neighbouring forestry and logging (6).
# Use complete preliminary fitted curves and row-standardised weights.
# Centring at each year is a diagnostic operation, not part of estimation.
# STPCA uses its original centred Fourier coefficient matrix and grid.
# The observed profiles provide an in-sample reference, not latent truth.

plm_require <- function(package) {
  if (!requireNamespace(package, quietly = TRUE))
    stop("Package '", package, "' is required. Install it with install.packages('",
         package, "') and restart the report.", call. = FALSE)
  invisible(TRUE)
}

plm_values <- function(x) {
  # Matrix input also permits independent tests without fitting any estimator.
  if (is.matrix(x)) return(x)
  if (methods::is(x, "funData")) return(methods::slot(x, "X"))
  stop("Expected a numeric matrix or a funData object.", call. = FALSE)
}

plm_validate_curves <- function(curves, label = "curves") {
  if (!is.list(curves) || !length(curves))
    stop(label, " must be a non-empty list of region-by-time matrices.", call. = FALSE)
  shape <- dim(curves[[1L]])
  good <- length(shape) == 2L && all(shape > 0L) &&
    all(vapply(curves, function(x) is.matrix(x) && is.numeric(x) &&
      identical(dim(x), shape) && all(is.finite(x)), logical(1)))
  if (!good) stop(label, ": inconsistent dimensions or non-finite values.", call. = FALSE)
  invisible(shape)
}

plm_assert_close <- function(actual, expected, label, tolerance = 1e-8) {
  if (!isTRUE(all.equal(as.numeric(actual), as.numeric(expected),
                       tolerance = tolerance, check.attributes = FALSE)))
    stop(label, " failed. Check the fitted object, basis, grid and region order.", call. = FALSE)
  invisible(TRUE)
}

plm_check_labels <- function(actual, expected, label) {
  # Never silently reorder an input. Unlabelled inputs are reported as positional.
  if (is.null(actual)) return("unlabelled: positional order assumed")
  if (!identical(trimws(as.character(actual)), trimws(as.character(expected))))
    stop(label, " has a different region order. Resolve this before analysis.", call. = FALSE)
  "region labels verified"
}

plm_centre <- function(curves) {
  plm_validate_curves(curves)
  lapply(curves, function(x) sweep(x, 2L, colMeans(x), FUN = "-"))
}

plm_row_weights <- function(W, n, region_names = NULL) {
  if (!is.matrix(W) || !is.numeric(W) || !identical(dim(W), c(n, n)) ||
      any(!is.finite(W)) || any(W < 0) || any(diag(W) != 0) || any(rowSums(W) <= 0))
    stop("Weights must be a finite, non-negative n by n matrix with zero diagonal",
         " and positive row sums. Isolated regions require an explicit policy.", call. = FALSE)
  if (!is.null(region_names)) {
    plm_check_labels(rownames(W), region_names, "Weight rows")
    plm_check_labels(colnames(W), region_names, "Weight columns")
  }
  Wr <- W / rowSums(W)
  if (max(abs(rowSums(Wr) - 1)) > 1e-12)
    stop("Row standardisation failed.", call. = FALSE)
  Wr
}

plm_moran_curves <- function(curves, W_row, pair = c(1L, 6L)) {
  # The columns are evaluation times. A zero denominator gives an undefined index.
  shape <- plm_validate_curves(curves)
  if (length(pair) != 2L || anyNA(pair) || any(!is.finite(pair)) ||
      any(pair != as.integer(pair)) || any(pair < 1L) ||
      any(pair > length(curves)) || pair[1L] == pair[2L])
    stop("pair must contain two different valid indicator numbers, in order.", call. = FALSE)
  if (!is.matrix(W_row) || !identical(dim(W_row), c(shape[1L], shape[1L])) ||
      any(!is.finite(W_row)) || any(W_row < 0) || any(diag(W_row) != 0) ||
      max(abs(rowSums(W_row) - 1)) > 1e-10)
    stop("W_row must be the corresponding row-standardised weight matrix.", call. = FALSE)
  # Curves must be centred over regions before either index is evaluated.
  if (any(vapply(curves, function(M)
    max(abs(colMeans(M))) > 1e-10 * max(1, max(abs(M))), logical(1))))
    stop("Centre each indicator across regions at every evaluation time.")
  num <- Reduce(`+`, lapply(curves, function(M) colSums(M * (W_row %*% M))))
  den <- Reduce(`+`, lapply(curves, function(M) colSums(M^2)))
  Rk <- curves[[pair[1L]]]; Rl <- curves[[pair[2L]]]
  num_b <- colSums(Rk * (W_row %*% Rl))
  den_b <- sqrt(colSums(Rk^2) * colSums(Rl^2))
  ratio <- function(a, b) {
    value <- a / b
    status <- ifelse(b == 0, "zero_denominator",
                     ifelse(is.finite(value), "defined", "nonfinite_ratio"))
    value[status != "defined"] <- NA_real_
    list(value = value, status = status)
  }
  mv <- ratio(num, den); bv <- ratio(num_b, den_b)
  data.frame(grid_index = seq_len(shape[2L]),
    multivariate_I = mv$value, bivariate_I = bv$value,
    multivariate_denominator = den, bivariate_denominator = den_b,
    multivariate_status = mv$status, bivariate_status = bv$status,
    stringsAsFactors = FALSE)
}

plm_reconstruct_mfaspca <- function(fit) {
  # Do not add fit$meanFunction and do not substitute a selected spatial-J fit.
  if (is.null(fit$mylistX) || is.null(fit$Function_proj) ||
      length(fit$mylistX) != length(fit$Function_proj))
    stop("mfasPCA fit must contain matching mylistX and Function_proj lists.", call. = FALSE)
  curves <- Map(function(scores, functions) {
    basis <- plm_values(functions)
    if (!is.matrix(scores) || ncol(scores) != nrow(basis))
      stop("mfasPCA score and eigenfunction dimensions differ.", call. = FALSE)
    scores %*% basis
  }, fit$mylistX, fit$Function_proj)
  plm_validate_curves(curves, "mfasPCA reconstruction")
  curves
}

plm_stpca_representation <- function(A, observed, K = 5L, verify_coefficients = TRUE) {
  # A is the coefficient-centred matrix already used for STPCA in the report.
  # K counts Fourier basis functions per indicator, NOT spatial components.
  plm_require("fda")
  shape <- plm_validate_curves(observed, "Observed data")
  n <- shape[1L]; T <- shape[2L]; d <- length(observed)
  if (length(K) == 1L) K <- rep(K, d)
  if (length(K) != d || anyNA(K) || any(!is.finite(K)) ||
      any(K != as.integer(K)) || any(K < 1L | K > T | K %% 2L == 0L))
    stop("K must give an odd Fourier basis size from 1 to T for every indicator.", call. = FALSE)
  K <- as.integer(K)
  if (!is.matrix(A) || !is.numeric(A) || !identical(dim(A), c(n, sum(K))) ||
      any(!is.finite(A))) stop("A does not match the observed data and Fourier sizes.", call. = FALSE)
  if (max(abs(colMeans(A))) > 1e-10 * max(1, max(abs(A))))
    stop("A is not region-centred. Use the centred A from the existing Polish analysis.", call. = FALSE)
  time <- seq_len(T) - 0.5
  bases <- lapply(K, function(k) fda::create.fourier.basis(c(0, T), nbasis = k))
  evaluated <- lapply(bases, function(b) fda::eval.basis(time, b))
  block <- split(seq_len(sum(K)), rep(seq_len(d), K))
  curves <- Map(function(ix, B) A[, ix, drop = FALSE] %*% t(B), block, evaluated)
  coefficient_error <- NA_real_
  if (isTRUE(verify_coefficients)) {
    # One inexpensive check of basis/grid/order, using the same least-squares
    # calls as matrix_A(). The A used by the analysis is never replaced.
    rebuilt <- do.call(cbind, Map(function(Y, b)
      t(fda::smooth.basis(time, t(Y), b)$fd$coefs), observed, bases))
    rebuilt <- scale(rebuilt, scale = FALSE)
    plm_assert_close(A, rebuilt, "STPCA coefficient reconstruction")
    coefficient_error <- max(abs(A - rebuilt))
  }
  plm_validate_curves(curves, "STPCA reconstruction")
  list(curves = curves, K = K, time = time, basis = evaluated,
       coefficient_check_max_abs_error = coefficient_error)
}

plm_compare_weights <- function(XS, mfaspca_fits, weights, A, years,
                               region_names, weight_labels = names(weights),
                               indicator_names = NULL, pair = c(1L, 6L),
                               K_stpca = 5L,
                               keep_reconstructions = TRUE) {
  # All fits are supplied by the existing Polish analysis; this function never
  # calls mfasPCA(), matrix_Moran(), permutation tests or model selectors.
  observed <- lapply(seq_along(XS), function(j) plm_values(XS[[j]]))
  shape <- plm_validate_curves(observed, "Observed data")
  n <- shape[1L]; T <- shape[2L]; d <- length(observed)
  region_names <- trimws(as.character(region_names))
  if (length(region_names) != n || anyNA(region_names) || anyDuplicated(region_names) ||
      any(!nzchar(region_names))) stop("Supply one unique region name per data row.", call. = FALSE)
  if (length(years) != T || !is.numeric(years) || any(!is.finite(years)) || any(diff(years) <= 0))
    stop("years must be a strictly increasing vector matching the observed grid.", call. = FALSE)
  if (!is.list(weights) || !length(weights) || is.null(names(weights)) ||
      anyNA(names(weights)) || any(!nzchar(names(weights))) || anyDuplicated(names(weights)) ||
      !is.list(mfaspca_fits) || !identical(names(weights), names(mfaspca_fits)))
    stop("weights and mfaspca_fits need identical unique names in identical order.", call. = FALSE)
  if (length(weight_labels) != length(weights) || anyNA(weight_labels))
    stop("Supply one display label per weight.", call. = FALSE)
  if (is.null(indicator_names)) indicator_names <- paste("Indicator", seq_len(d))
  if (length(indicator_names) != d || anyNA(indicator_names))
    stop("Indicator names do not match XS.", call. = FALSE)
  observed_order <- vapply(seq_len(d), function(j)
    plm_check_labels(rownames(observed[[j]]), region_names, paste("Indicator", j)), "")
  A_order <- plm_check_labels(rownames(A), region_names, "STPCA coefficient rows")
  grids <- lapply(seq_len(d), function(j)
    if (methods::is(XS[[j]], "funData")) XS[[j]]@argvals[[1L]] else seq_len(T))
  if (!all(vapply(grids, function(g) identical(as.numeric(g), as.numeric(grids[[1L]])), logical(1))))
    stop("All indicators must have the same ordered evaluation grid.", call. = FALSE)
  observed_c <- plm_centre(observed)
  st <- plm_stpca_representation(A, observed, K_stpca, verify_coefficients = TRUE)
  tables <- summaries <- checks <- reconstructions <- vector("list", length(weights))
  names(tables) <- names(summaries) <- names(checks) <- names(reconstructions) <- names(weights)
  for (i in seq_along(weights)) {
    tag <- names(weights)[i]; W <- weights[[i]]; fit <- mfaspca_fits[[i]]
    Wr <- plm_row_weights(W, n, region_names)
    if (!is.null(fit$W_used)) {
      Ws <- (W + t(W)) / 2; Ws <- Ws / sum(Ws)
      plm_assert_close(fit$W_used, Ws, paste(tag, "fitted spatial weights"))
    }
    fitted <- plm_reconstruct_mfaspca(fit)
    if (length(fitted) != d || !identical(dim(fitted[[1L]]), shape))
      stop(tag, ": mfasPCA reconstruction differs from observed data dimensions.", call. = FALSE)
    for (j in seq_len(d)) {
      plm_check_labels(rownames(fit$mylistX[[j]]), region_names,
                       paste(tag, "mfasPCA score rows, indicator", j))
      if (methods::is(fit$Function_proj[[j]], "funData"))
        plm_assert_close(fit$Function_proj[[j]]@argvals[[1L]], grids[[j]],
                         paste(tag, "mfasPCA basis grid"))
    }
    centred <- plm_centre(fitted)
    variants <- list(observed_centred = observed_c,
                     mfaspca_centred = centred, stpca_centred = st$curves)
    method_names <- c("Observed", "mfasPCA", "STPCA")
    variant_names <- c("observed_centred", "centred", "centred")
    computed <- lapply(variants, plm_moran_curves, W_row = Wr, pair = pair)
    tables[[i]] <- do.call(rbind, lapply(seq_along(variants), function(v)
      data.frame(weight = tag, weight_label = weight_labels[i],
        method = method_names[v], variant = variant_names[v],
        representation = if (v == 1L) "observed range-scaled curves" else
          "all retained preliminary coordinates",
        year = years, first_variable = pair[1L], spatially_weighted_variable = pair[2L],
        first_indicator = indicator_names[pair[1L]],
        spatially_weighted_indicator = indicator_names[pair[2L]],
        computed[[v]], stringsAsFactors = FALSE)))
    reference <- computed$observed_centred
    # Compare each fitted profile with the centred observed reference.
    summaries[[i]] <- do.call(rbind, lapply(c(2L, 3L), function(v) {
      z <- computed[[v]]
      good_mv <- is.finite(z$multivariate_I) & is.finite(reference$multivariate_I)
      good_bv <- is.finite(z$bivariate_I) & is.finite(reference$bivariate_I)
      data.frame(weight = tag, weight_label = weight_labels[i], method = method_names[v],
        variant = "centred", n_regions = n, n_indicators = d, n_years = T,
        preliminary_coordinates = if (v == 2L) sum(vapply(fit$mylistX, ncol, 0L)) else ncol(A),
        spatial_component_budget = "not truncated",
        mv_RMSE_observed = if (all(good_mv)) sqrt(mean((z$multivariate_I - reference$multivariate_I)^2)) else NA_real_,
        bv_RMSE_observed = if (all(good_bv)) sqrt(mean((z$bivariate_I - reference$bivariate_I)^2)) else NA_real_,
        mv_sign_agreement_observed = if (all(good_mv)) mean(sign(z$multivariate_I) == sign(reference$multivariate_I)) else NA_real_,
        defined_mv_years = sum(good_mv), defined_bv_years = sum(good_bv),
        mv_status = if (all(good_mv)) "complete" else "undefined_years: aggregate not calculated",
        bv_status = if (all(good_bv)) "complete" else "undefined_years: aggregate not calculated",
        stringsAsFactors = FALSE)
    }))
    checks[[i]] <- data.frame(weight = tag,
      weight_row_order = plm_check_labels(rownames(W), region_names, paste(tag, "weight rows")),
      weight_column_order = plm_check_labels(colnames(W), region_names, paste(tag, "weight columns")),
      observed_order = if (all(observed_order == "region labels verified")) "region labels verified" else "some matrices unlabelled: positional order assumed",
      stpca_coefficient_order = A_order,
      weight_row_sum_max_error = max(abs(rowSums(Wr) - 1)),
      stpca_coefficient_check_max_error = st$coefficient_check_max_abs_error,
      stpca_curve_max_abs_regional_mean = max(vapply(st$curves, function(M) max(abs(colMeans(M))), 0)),
      mfaspca_centred_max_abs_regional_mean = max(vapply(centred, function(M) max(abs(colMeans(M))), 0)),
      observed_centred_max_abs_regional_mean = max(vapply(observed_c, function(M) max(abs(colMeans(M))), 0)),
      stringsAsFactors = FALSE)
    if (isTRUE(keep_reconstructions)) reconstructions[[i]] <- variants
  }
  result <- list(curves = do.call(rbind, tables), summary = do.call(rbind, summaries),
    checks = do.call(rbind, checks),
    metadata = list(pair = as.integer(pair),
      years = years, region_order = region_names, indicator_names = indicator_names,
      K_stpca = st$K, stpca_evaluation_grid = st$time,
      mfaspca_evaluation_grid = grids[[1L]],
      weight_rule = "supplied W / rowSums(W); estimator W is unchanged",
      reconstruction = "all retained preliminary coordinates; no spatial-J truncation",
      centring = "empirical regional centring after mfasPCA reconstruction; STPCA A already centred",
      reference = "empirically region-centred observed range-scaled data; not a latent oracle",
      error_rule = "equal weight for each observed year; an undefined year makes that aggregate NA",
      additional_permutation_tests = 0L, session_info = utils::sessionInfo()),
    reconstructions = if (isTRUE(keep_reconstructions)) reconstructions else NULL)
  rownames(result$curves) <- rownames(result$summary) <- rownames(result$checks) <- NULL
  result
}

plm_plot_comparison <- function(result, weights = unique(result$curves$weight)) {
  plm_require("ggplot2")
  if (!length(weights) || any(!weights %in% result$curves$weight))
    stop("Requested plot weights are not present in the saved result.", call. = FALSE)
  z <- result$curves[result$curves$weight %in% weights, ]
  labels <- unique(z[, c("weight", "weight_label")])
  z$weight_label <- factor(z$weight_label,
    levels = labels$weight_label[match(weights, labels$weight)])
  z$method <- factor(z$method, levels = c("Observed", "mfasPCA", "STPCA"))
  mv <- z; mv$value <- mv$multivariate_I; mv$statistic <- "Multivariate: all indicators"
  bv <- z; bv$value <- bv$bivariate_I
  bv$statistic <- paste0("Bivariate: ", result$metadata$pair[1L], " to neighbours of ", result$metadata$pair[2L])
  plot_data <- rbind(bv, mv)
  plot_data$statistic <- factor(plot_data$statistic, levels = c(unique(bv$statistic), unique(mv$statistic)))
  # Explicit gaps prevent a line from bridging a year where the ratio is undefined.
  plot_data <- plot_data[order(plot_data$weight_label, plot_data$statistic,
                              plot_data$method, plot_data$grid_index), ]
  key <- interaction(plot_data$weight_label, plot_data$statistic, plot_data$method, drop = TRUE)
  plot_data$segment <- ave(as.integer(!is.finite(plot_data$value)), key, FUN = cumsum)
  plot_data$line_group <- interaction(key, plot_data$segment, drop = TRUE)
  ggplot2::ggplot(plot_data, ggplot2::aes(x = year, y = value, colour = method,
                                        linetype = method, group = line_group)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
    ggplot2::geom_line(linewidth = 0.65, na.rm = TRUE) +
    ggplot2::geom_point(size = 0.9, na.rm = TRUE) +
    ggplot2::facet_grid(weight_label ~ statistic, scales = "free_y") +
    ggplot2::scale_colour_manual(values = c(Observed = "#333333", mfasPCA = "#0072B2", STPCA = "#D55E00")) +
    ggplot2::scale_linetype_manual(values = c(Observed = "dotted", mfasPCA = "solid", STPCA = "dashed")) +
    ggplot2::scale_x_continuous(breaks = pretty(result$metadata$years, n = 5)) +
    ggplot2::labs(x = "Year", y = "Functional Moran's I", colour = NULL, linetype = NULL,
      caption = "All retained preliminary coordinates; common regional centring. Observed data are a descriptive reference.") +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
                   plot.caption = ggplot2::element_text(hjust = 0))
}
