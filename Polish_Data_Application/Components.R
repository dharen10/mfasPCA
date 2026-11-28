# Sign-specific components and the second positive joint component.
# Integrated squared loading shares use the trapezoidal weights of the
# fitted grid and are checked against the corresponding eigenvector blocks.
# Scores are centred only for mapping and regional interpretation.
# The native sign orientation is retained in these calculations.

# Select signed components for descriptive displays, not permutation inference.
# This tolerance is separate from the numerical rank eligibility in the tests.
pick_indices <- function(vals, sign = c("plus","minus"), K = 2, tol = 1e-10) {
  sign <- match.arg(sign)
  if (sign == "plus") {
    idx <- which(vals > tol)
    if (!length(idx)) return(integer(0))
    idx[order(vals[idx], decreasing = TRUE)][seq_len(min(K, length(idx)))]
  } else {
    idx <- which(vals < -tol)
    if (!length(idx)) return(integer(0))
    idx[order(abs(vals[idx]), decreasing = TRUE)][seq_len(min(K, length(idx)))]
  }
}

trapezoid_weights <- function(grid) {
  grid <- as.numeric(grid)
  d <- diff(grid)
  stopifnot(length(grid) >= 2L, all(is.finite(grid)), all(d > 0))
  c(d[1L] / 2, (head(d, -1L) + tail(d, -1L)) / 2,
    tail(d, 1L) / 2)
}

numerically_equal <- function(x, y, tolerance = 1e-8) {
  isTRUE(all.equal(x, y, tolerance = tolerance, check.attributes = FALSE))
}

# Shares use all same-sign eigenvalue magnitudes; above_zero_eps is descriptive.
signed_spectrum <- function(fit, setting) {
  values <- as.numeric(fit$values)
  rows <- lapply(c("positive", "negative"), function(side) {
    idx <- if (side == "positive") which(values > 0) else which(values < 0)
    idx <- idx[order(abs(values[idx]), decreasing = TRUE)]
    if (!length(idx)) return(NULL)
    mass <- sum(abs(values[idx]))
    data.frame(setting = setting, sign = side, rank = seq_along(idx),
      eigen_index = idx, eigenvalue = values[idx],
      share_percent = 100 * abs(values[idx]) / mass,
      CPVE_percent = 100 * cumsum(abs(values[idx])) / mass,
      above_zero_eps = abs(values[idx]) > 1e-12)
  })
  do.call(rbind, rows)
}

extract_pc2 <- function(fit, kind, XS, years, regions, indicator_names) {
  meta <- list(label = weight_labels[kind], tag = paste0("W", kind))
  positive <- pick_indices(as.numeric(fit$values), "plus", K = 2L)
  if (length(positive) < 2L)
    stop("No second positive component is available for ", meta$tag)
  component <- positive[2L]
  stopifnot(length(fit$functions) == length(indicator_names),
            length(fit$values) == sum(fit$MaxP),
            numerically_equal(fit$X %*% fit$vectors, fit$scores))
  energy <- block_energy <- numeric(length(fit$functions))
  rows <- vector("list", length(fit$functions))
  first <- 1L
  for (j in seq_along(fit$functions)) {
    grid <- as.numeric(fit$functions[[j]]@argvals[[1L]])
    stopifnot(identical(grid, as.numeric(XS[[j]]@argvals[[1L]])),
              length(grid) == length(years))
    loading <- as.numeric(fit$functions[[j]]@X[component, ])
    tw <- trapezoid_weights(grid)
    last <- first + as.integer(fit$MaxP[j]) - 1L
    block <- first:last
    reconstructed <- as.numeric(t(fit$vectors[block, component, drop = FALSE]) %*%
                                  fit$Function_proj[[j]]@X)
    stopifnot(all(is.finite(loading)), numerically_equal(loading, reconstructed))
    energy[j] <- sum(tw * loading^2)
    block_energy[j] <- sum(fit$vectors[block, component]^2)
    rows[[j]] <- data.frame(
      W_KIND = kind, weight = meta$tag, variable = j,
      indicator = indicator_names[j], eigen_index = component,
      positive_rank = 2L, grid_index = grid, year = years,
      native_loading = loading)
    first <- last + 1L
  }
  stopifnot(all(is.finite(energy)), sum(energy) > 0,
            abs(sum(energy) - 1) < 1e-6,
            numerically_equal(energy, block_energy))
  share <- 100 * energy / sum(energy)
  ranked <- order(-share, seq_along(share))
  top_four <- head(ranked, 4L)
  shares <- data.frame(
    W_KIND = kind, weight = meta$tag, weight_label = meta$label,
    variable = seq_along(share), indicator = indicator_names,
    p_j = as.integer(fit$MaxP), eigen_index = component,
    positive_rank = 2L, loading_energy = energy, q_j2_percent = share,
    loading_rank = match(seq_along(share), ranked),
    in_top_four = seq_along(share) %in% top_four)
  stopifnot(abs(sum(shares$q_j2_percent) - 100) < 1e-8)
  scores <- as.numeric(fit$scores[, component])
  region_scores <- data.frame(
    W_KIND = kind, weight = meta$tag, eigen_index = component,
    positive_rank = 2L, region = regions,
    native_score = scores, centered_score = scores - mean(scores))
  list(kind = kind, meta = meta, component = component,
       eigenvalue = as.numeric(fit$values[component]),
       shares = shares, loadings = do.call(rbind, rows), scores = region_scores,
       ranked = ranked, top_four = top_four,
       tie_at_top_four_boundary = abs(share[ranked[4L]] - share[ranked[5L]]) < 1e-10,
       quadrature_energy_total = sum(energy),
       block_energy_max_error = max(abs(energy - block_energy)))
}
