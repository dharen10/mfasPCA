# Fixed-representation regional permutation tests.
# The full-spectrum procedures and the original stopping selector are separate.
# Rank diagnostics require the specified numerical checks; they do not estimate
# the number of population signal components.


# Monte Carlo greater-tail p-value, including ties.
.e4p_p <- function(o, s) (1 + sum(s >= o)) / (length(s) + 1)


# Order the nonnegative magnitudes for one sign.
.e4p_side <- function(v, sg) sort(pmax(sg * v, 0), decreasing = TRUE)


# Sum all remaining magnitudes; the first tail equals the omnibus sum.
.e4p_tails <- function(x) {
  z <- rev(cumsum(rev(x)))
  if (length(z)) z[1] <- sum(x)
  z
}


# Recompute the complete spectrum for each regional permutation.
# The original stopping selector also uses its separate SVD route when p > n.
e4p_spectra <- function(C, W, P) {
  n <- nrow(C); q <- ncol(C)
  full <- function(ix) eigen(crossprod(C[ix, , drop = FALSE], W %*% C[ix, , drop = FALSE]),
                             symmetric = TRUE, only.values = TRUE)$values
  obs <- full(seq_len(n))
  sims <- matrix(vapply(seq_len(ncol(P)), function(b) full(P[, b]), numeric(q)), q, ncol(P))
  legacy <- list(obs = obs, perm = sims, route = "full_coordinate_matrix")
  if (q > n) {
    ss <- svd(C); r <- sum(ss$d > max(ss$d) * 1e-10)
    U <- ss$u[, seq_len(r), drop = FALSE]; S <- ss$d[seq_len(r)]
    old <- function(ix) {
      if (!r) return(numeric())
      M <- crossprod(U[ix, , drop = FALSE], W %*% U[ix, , drop = FALSE])
      eigen(S * t(S * M), symmetric = TRUE, only.values = TRUE)$values
    }
    legacy <- list(obs = old(seq_len(n)),
                   perm = matrix(unlist(lapply(seq_len(ncol(P)), function(b) old(P[, b]))), r, ncol(P)),
                   route = "original_SVD_relative_1e-10", retained_singular_values = S)
  }
  list(full = list(obs = obs, perm = sims), legacy = legacy)
}


# Numerical eligibility thresholds and rank bounds. STPCA requires centring.
e4p_policy <- function(fit) {
  C <- fit$C; W <- fit$W_sym; n <- nrow(C); q <- ncol(C)
  means <- colMeans(C); ct <- 100 * .Machine$double.eps * apply(abs(C), 2, max)
  centred <- all(abs(means) <= ct)
  is_mf <- startsWith(fit$method, "mfasPCA")
  scale <- norm(C, "2")^2 * norm(W, "2")
  tau <- if (is_mf) 1e-12 else max(n, q) * .Machine$double.eps * scale
  if (!is.finite(tau) || (!is_mf && scale > 0 && tau == 0)) stop("Numerical threshold overflow/underflow")
  list(tau = tau, rank_bound = min(q, if (is_mf) n else n - 1L), scale = scale,
       rule = if (is_mf) "mfasPCA_absolute_1e-12" else "STPCA_dimension_eps_product_norm",
       centring_verified = centred, centring_required = !is_mf,
       column_means = means, centring_tolerance = ct)
}


# Original sequential selector: truncate to the observed eligible sign count,
# then stop at the first raw p-value that does not reject.
e4p_legacy <- function(sp, alpha = 0.05, tol = 1e-12) {
  B <- ncol(sp$perm)
  omobs <- vapply(c(1, -1), function(sg) sum(pmax(sg * sp$obs, 0)), 0)
  omperm <- sapply(seq_len(B), function(b) vapply(c(1, -1), function(sg)
    sum(pmax(sg * sp$perm[, b], 0)), 0))
  raw <- vapply(1:2, function(i) .e4p_p(omobs[i], omperm[i, ]), 0)
  omni <- data.frame(sign = c("positive", "negative"), statistic = omobs,
                     p_raw = raw, p_holm = p.adjust(raw, "holm"))
  omni$reject <- omni$p_holm < alpha
  sides <- lapply(c(1, -1), function(sg) {
    o <- .e4p_side(sp$obs, sg); r <- sum(o > tol)
    if (!r) return(list(J = 0L, first_nonrejection = NA_integer_,
      table = data.frame(rank = integer(), statistic = numeric(), p_raw = numeric(),
                         reject_raw = logical(), reached = logical(), selected = logical()),
      permuted = matrix(numeric(), 0L, B)))

    tail_sum <- function(v) rev(cumsum(rev(v[seq_len(r)])))
    To <- tail_sum(o)
    TP <- vapply(seq_len(B), function(b) {
      x <- .e4p_side(sp$perm[, b], sg)
      tail_sum(c(x, rep(0, max(0, r - length(x)))))
    }, numeric(r))
    TP <- matrix(TP, r, B)
    pv <- vapply(seq_len(r), function(i) .e4p_p(To[i], TP[i, ]), 0)
    rej <- pv < alpha
    J <- if (!rej[1]) 0L else if (all(rej)) r else which(!rej)[1] - 1L
    list(J = J, first_nonrejection = if (all(rej)) NA_integer_ else J + 1L,
         table = data.frame(rank = seq_len(r), statistic = To, p_raw = pv,
           reject_raw = rej, reached = seq_len(r) <= min(J + 1L, r), selected = seq_len(r) <= J),
         permuted = TP)
  })
  names(sides) <- c("positive", "negative")
  list(omnibus = omni, omnibus_permuted = omperm, sides = sides,
       J_test = vapply(sides, `[[`, 0L, "J"), route = sp$route,
       limitation = "Original observed-count-truncated tails; no corrected selection adopted")
}


# Full-spectrum omnibus, componentwise and complete-tail Holm procedures.
# The cap limits eligible tail starts, not the eigenvalue mass in each tail.
# Withhold rank diagnostics when eligible sign counts or rank bounds fail.
e4p_diagnostics <- function(sp, policy, alpha = 0.05, tail_max = 20L) {
  B <- ncol(sp$perm); q <- length(sp$obs)
  counts <- c(positive = sum(sp$obs > policy$tau), negative = sum(sp$obs < -policy$tau))
  pc <- vapply(seq_len(B), function(b) c(sum(sp$perm[, b] > policy$tau),
                                        sum(sp$perm[, b] < -policy$tau)), numeric(2))
  reason <- if (policy$centring_required && !policy$centring_verified) "STPCA centring not verified" else
    if (sum(counts) > policy$rank_bound || any(colSums(pc) > policy$rank_bound)) "Eligible counts exceed rank bound" else
    if (any(pc != counts)) "Eligible sign counts vary across permutations" else "Numerical checks passed; inferential calibration not established"
  available <- (!policy$centring_required || policy$centring_verified) &&
    sum(counts) <= policy$rank_bound && all(colSums(pc) <= policy$rank_bound) && all(pc == counts)
  side <- lapply(c(1, -1), function(sg) {
    o <- .e4p_side(sp$obs, sg)
    pm <- matrix(vapply(seq_len(B), function(b) .e4p_side(sp$perm[, b], sg), numeric(q)), q, B)
    tails <- .e4p_tails(o)
    tp <- matrix(vapply(seq_len(B), function(b) .e4p_tails(pm[, b]), numeric(q)), q, B)
    omni <- c(statistic = sum(o), p_raw = .e4p_p(sum(o), tp[1, ]))
    r <- sum(o > policy$tau)
    tab <- function(obs, perm, k) {
      if (!available || !k) return(data.frame(rank = integer(), statistic = numeric(),
        p_raw = numeric(), p_holm = numeric(), reject = logical()))
      ii <- seq_len(k)
      raw <- vapply(ii, function(i) .e4p_p(obs[i], perm[i, ]), 0)
      adj <- p.adjust(raw, "holm")
      data.frame(rank = ii, statistic = obs[ii], p_raw = raw, p_holm = adj, reject = adj < alpha)
    }
    component <- tab(o, pm, r); tail <- tab(tails, tp, min(r, tail_max))
    if (nrow(tail) && (!identical(tail$statistic[1], unname(omni[1])) ||
                      !identical(tail$p_raw[1], unname(omni[2])))) stop("Tail-1/omnibus identity failed")
    list(omni = omni, omnibus_permuted = tp[1, ], component = component, tail = tail,
         component_permuted = pm[seq_len(nrow(component)), , drop = FALSE],
         tail_permuted = tp[seq_len(nrow(tail)), , drop = FALSE])
  })
  names(side) <- c("positive", "negative")
  omni <- data.frame(sign = names(side), statistic = vapply(side, function(s) s$omni[1], 0),
                    p_raw = vapply(side, function(s) s$omni[2], 0), row.names = NULL)
  omni$p_holm <- p.adjust(omni$p_raw, "holm"); omni$reject <- omni$p_holm < alpha
  list(omnibus = omni, sides = side, policy = policy,
       status = list(available = available, state = if (!available) "withheld" else
         if (!sum(counts)) "no_eligible_ranks" else "computed", reason = reason,
         observed_counts = counts, permutation_counts = pc),
       tail_max = tail_max, alpha = alpha)
}


# Permute whole regional rows, keeping the fitted representation and weights fixed.
# The same permutations are used for the full-spectrum and original procedures.
e4p_run <- function(fit, B = 199L, alpha = 0.05, tail_max = 20L, P = NULL) {
  C <- fit$C; W <- fit$W_sym; n <- nrow(C)
  if (!is.matrix(C) || !ncol(C) || any(!is.finite(C)) ||
      !is.matrix(W) || !identical(dim(W), c(n, n)) || any(!is.finite(W)) ||
      max(abs(W - t(W))) > 1e-10) stop("Invalid fixed representation or spatial weights")
  if (length(B) != 1 || !is.finite(B) || B < 1 || B != as.integer(B) ||
      length(alpha) != 1 || !is.finite(alpha) || alpha <= 0 || alpha >= 1 ||
      length(tail_max) != 1 || !is.finite(tail_max) || tail_max < 1 || tail_max > 20 ||
      tail_max != as.integer(tail_max)) stop("Invalid permutation controls")
  if (is.null(P)) P <- vapply(seq_len(B), function(b) sample.int(n), integer(n))
  if (!is.matrix(P) || !identical(dim(P), c(n, as.integer(B))) ||
      anyNA(P) || any(vapply(seq_len(B), function(b) !identical(sort(as.integer(P[, b])), seq_len(n)) ||
                 any(P[, b] != as.integer(P[, b])), logical(1)))) stop("Invalid joint-row permutations")
  sp <- e4p_spectra(C, W, P)
  list(full = e4p_diagnostics(sp$full, e4p_policy(fit), alpha, tail_max),
       legacy = e4p_legacy(sp$legacy, alpha), spectra = sp, permutations = P,
       B = B, alpha = alpha, p_rule = "(1 + count(permuted >= observed))/(B + 1)")
}
