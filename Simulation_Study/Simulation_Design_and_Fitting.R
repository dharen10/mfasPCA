# Data generation and model fitting for the simulation study.


# Scenario identifiers: manuscript C is D_boundary_mean.
# C_switch and E_spillover are additional simulation settings.
e4f_scenarios <- function() list(
  A_interior = list(shape = "interior"),
  B_boundary = list(shape = "boundary"),
  C_switch = list(shape = "switch"),
  D_boundary_mean = list(shape = "boundary", mu = TRUE),
  E_spillover = list(shape = "interior", spill = TRUE))


# Order of the five fits, also used for their permutation streams.
e4f_methods <- function() c("mfasPCA_PVE", "mfasPCA_BIC", "STPCA_BIC",
                             "mfasPCA_k15", "STPCA_Kfix")


# Load the simulation-specific estimation functions and formula terms.
e4f_helper <- function(path = "Functions.R") {
  for (p in c("mgcv", "funData"))
    if (!requireNamespace(p, quietly = TRUE)) stop("Install package: ", p)

  env <- new.env(parent = asNamespace("stats"))
  for (nm in c("s", "te")) env[[nm]] <- getExportedValue("mgcv", nm)
  for (nm in c("funData", "as.funData", "dimSupp"))
    env[[nm]] <- getExportedValue("funData", nm)

  sys.source(path, envir = env)
  env
}


# Normalise a functional template to unit mean squared value.
.e4f_unit_rms <- function(f) f / sqrt(mean(f^2))


# Orthonormalise under the equally weighted grid inner product.
.e4f_grid_orth <- function(M) qr.Q(qr(M)) * sqrt(nrow(M))


# Positive and negative functional signals and their localisation windows.
e4f_shapes <- function(type, t) {
  if (type == "interior") {
    bump <- function(c, h) pmax(1 - ((t - c) / h)^2, 0)^3
    G <- bump(0.25, 0.20); L <- bump(0.75, 0.20)
    winG <- t >= 0.05 & t <= 0.45; winL <- t >= 0.55 & t <= 0.95
  } else if (type == "boundary") {
    G <- exp(-t / 0.06); L <- exp(-(1 - t) / 0.06)
    winG <- t <= 0.20; winL <- t >= 0.80
  } else if (type == "switch") {
    G <- 1 / (1 + exp((t - 0.5) / 0.01)); L <- 1 - G
    winG <- t < 0.5; winL <- t >= 0.5
  } else stop("Unknown original shape")
  list(G = .e4f_unit_rms(G), L = .e4f_unit_rms(L), winG = winG, winL = winL)
}


# Generate ten variables on the midpoint grid. Both spatial factors use W_row.
.e4f_gen_data <- function(sc, W0, T, d = 10, rhoG = 0.8, rhoL = -0.8,
                          a = c(1, 1), eta_eps = 0.5, kappa = 1, c_spill = 1) {
  n <- nrow(W0); Wr <- W0 / rowSums(W0); t <- ((1:T) - 0.5) / T
  stdz <- function(z) (z - mean(z)) / sd(z)
  sar <- function(rho) stdz(solve(diag(n) - rho * Wr, rnorm(n)))
  # Generate and standardise the two regional factors.
  ZG <- sar(rhoG); ZL <- sar(rhoL)
  sh <- e4f_shapes(sc$shape, t)
  # Variable-specific loadings and orthonormal nuisance functions.
  bG <- rep(1 / sqrt(d), d)
  bL <- sqrt(2 / d) * cos(pi * ((1:d) - 0.5) / d)
  nu <- .e4f_grid_orth(cbind(1, t - 0.5))
  A <- sum(a^2)
  gam_ <- sqrt(kappa * A / (2 * d))
  sig <- sqrt(eta_eps * 2 * A / d)
  if (isTRUE(sc$spill)) {
    psiX <- .e4f_unit_rms(pmax(1 - ((t - 0.5) / 0.12)^2, 0)^3)
    ZX <- stdz(rnorm(n)); WZX <- stdz(as.numeric(Wr %*% ZX))
  }
  # L is the latent signal including nuisance variation, excluding mean and noise.
  L <- Y <- vector("list", d)
  for (j in 1:d) {
    Lj <- a[1] * outer(ZG, bG[j] * sh$G) + a[2] * outer(ZL, bL[j] * sh$L) +
      gam_ * (outer(rnorm(n), nu[, 1]) + outer(rnorm(n), nu[, 2]))
    if (isTRUE(sc$spill)) {
      if (j == 3) Lj <- Lj + c_spill * outer(ZX, psiX)
      if (j == 2) Lj <- Lj + c_spill * outer(WZX, psiX)
    }
    muj <- if (isTRUE(sc$mu)) 3 + 0.5 * sin(pi * t) + 0.2 * j / d else rep(0, T)
    L[[j]] <- Lj
    Y[[j]] <- matrix(muj, n, T, byrow = TRUE) + Lj + sig * matrix(rnorm(n * T), n, T)
  }
  list(Y = Y, L = L, t = t, ZG = ZG, ZL = ZL, sh = sh,
       gG = lapply(1:d, function(j) bG[j] * sh$G),
       gL = lapply(1:d, function(j) bL[j] * sh$L))
}


# Generate observations for one scenario and spatial design.
e4f_generate <- function(design, scenario, rhoG = 0.8, rhoL = -0.8) {
  if (length(scenario) != 1L || !scenario %in% names(e4f_scenarios()))
    stop("Unknown original scenario")
  e4w_check_sar(design, data.frame(rhoG = rhoG, rhoL = rhoL))
  out <- .e4f_gen_data(e4f_scenarios()[[scenario]], design$W0, design$T,
                        rhoG = rhoG, rhoL = rhoL)
  out$identity <- list(design = design$id, scenario = scenario, rhoG = rhoG, rhoL = rhoL)
  out
}


# Choose the modal curve-wise BIC minimum, favouring smaller candidates in ties.
.e4f_bic_modal <- function(bic) {
  if (!is.matrix(bic) || !ncol(bic) || anyNA(bic)) stop("Invalid BIC candidates")
  which.max(tabulate(apply(bic, 1, which.min), nbins = ncol(bic)))
}


# Smooth the residual second moments to select the preliminary basis.
# The final regularised scores are estimated by PACE_S().
.e4f_smooth <- function(X, Y, W, nbasis, helper) {
  s <- mgcv::s; te <- mgcv::te
  D <- ncol(Y); I <- nrow(Y); d.vec <- rep(X, each = I)
  gam0 <- mgcv::gam(as.vector(W %*% Y) ~ s(d.vec, k = nbasis))
  mu <- as.numeric(mgcv::predict.gam(gam0, newdata = data.frame(d.vec = X)))
  Y.tilde <- Y - matrix(mu, I, D, byrow = TRUE)
  G.0 <- crossprod(Y.tilde) / I
  diag.G0 <- diag(G.0); diag(G.0) <- NA
  row.vec <- rep(X, each = D); col.vec <- rep(X, D)
  fitG <- mgcv::gam(as.vector(G.0) ~ te(row.vec, col.vec, k = nbasis))
  cov <- matrix(mgcv::predict.gam(fitG, newdata = data.frame(row.vec, col.vec)), D, D)
  cov <- (cov + t(cov)) / 2
  w <- helper$.intWeights_trap(X)
  V <- sqrt(w) * t(sqrt(w) * t(cov))
  e <- eigen(V, symmetric = TRUE)
  list(X = X, mu = mu, Y.tilde = Y.tilde, w = w, e = e,
       ev_pos = pmax(e$values, 0), nbasis = nbasis, bic = stats::BIC(fitG))
}


# Smallest dimension strictly exceeding the positive spectral-mass threshold.
.e4f_pve <- function(sm, eta) {
  k <- which(cumsum(sm$ev_pos) / sum(sm$ev_pos) > eta)
  if (!length(k)) stop("Original univariate PVE selection is undefined")
  min(k)
}


# Select FPC counts using curve-wise least-squares BIC and modal aggregation.
.e4f_dimension_bic <- function(sm, kmax) {
  T <- length(sm$X)
  kmax <- min(kmax, sum(sm$e$values > 1e-10 * max(sm$e$values)), T - 2)
  if (kmax < 1) stop("No eligible FPC BIC candidate")
  bic <- sapply(seq_len(kmax), function(k) {
    E <- matrix(sm$e$vectors[, seq_len(k)] / sqrt(sm$w), T, k)
    rss <- rowSums((sm$Y.tilde - sm$Y.tilde %*% E %*% solve(crossprod(E), t(E)))^2)
    T * log(rss / T) + k * log(T)
  })
  bic <- matrix(bic, ncol = kmax)
  list(npc = .e4f_bic_modal(bic), bic = bic, candidates = seq_len(kmax))
}


# Fourier coefficients and evaluated basis on the STPCA midpoint grid.
.e4f_fourier <- function(Yj, K) {
  T <- ncol(Yj); time <- (1:T) - 0.5
  basis <- fda::create.fourier.basis(c(0, T), K)
  fd <- fda::smooth.basis(time, t(Yj), basis)$fd
  list(coef = t(fd$coefs), basis = fda::eval.basis(time, basis))
}


# Fit all five specifications to the same simulated dataset.
# The candidate dimensions and fixed Fourier sizes depend on the grid length.
e4f_fit_all <- function(dat, design, helper, eta = 0.99, kmax_bic = 15L) {
  if (!requireNamespace("fda", quietly = TRUE)) stop("Install package: fda")
  if (!is.finite(eta) || eta <= 0 || eta >= 1 || kmax_bic < 1)
    stop("Require 0 < eta < 1 and kmax_bic >= 1")
  T <- length(dat$t); d <- length(dat$Y)
  if (!T %in% c(17L, 101L) || T != design$T || d != 10L ||
      any(vapply(dat$Y, function(M) !identical(dim(M), c(as.integer(design$n), as.integer(T))) ||
                   any(!is.finite(M)), logical(1)))) stop("Unexpected Experiment 4 data dimensions")
  grid <- if (T == 101) c(3, 5, 7, 9, 11, 15, 21) else c(3, 5, 7, 9, 11)
  Kfix <- if (T == 101) 15 else 9
  W <- design$W_sym
  # Select the smoothing basis size by covariance BIC.
  sel <- lapply(dat$Y, function(Y) {
    sms <- lapply(grid, function(k) .e4f_smooth(dat$t, Y, W, k, helper))
    bics <- vapply(sms, `[[`, 0, "bic")
    best <- sms[[which.min(bics)]]
    fixed <- if (15 %in% grid) sms[[match(15, grid)]] else
      .e4f_smooth(dat$t, Y, W, 15, helper)
    list(best = best, fixed = fixed, bic = bics)
  })
  # Select preliminary FPC counts by BIC or the 99% rule.
  dims <- lapply(sel, function(x) .e4f_dimension_bic(x$best, kmax_bic))
  nb <- vapply(sel, function(x) x$best$nbasis, 0)
  pp <- vapply(sel, function(x) .e4f_pve(x$best, eta), 0)
  pb <- vapply(dims, `[[`, 0, "npc")
  pf <- vapply(sel, function(x) .e4f_pve(x$fixed, eta), 0)
  # Reuse identical preliminary fits within this dataset.
  cache <- new.env(parent = emptyenv())
  mf <- function(ks, ps) {
    uni <- lapply(seq_len(d), function(j) {
      key <- paste(j, ks[j], ps[j], sep = ":")
      if (!exists(key, cache, inherits = FALSE)) cache[[key]] <- helper$PACE_S(
        funData::funData(argvals = dat$t, X = dat$Y[[j]]), W, predData = NULL,
        nbasis = ks[j], pve = 0.99, npc = ps[j], makePD = FALSE, cov.weight.type = "none")
      cache[[key]]
    })
    # Stack the uncentred preliminary scores and solve the spatial eigenproblem.
    Xi <- do.call(cbind, lapply(uni, `[[`, "scores"))

    e <- eigen(t(Xi) %*% W %*% Xi)
    list(values = Re(e$values), vectors = Re(e$vectors), C = Xi, W_sym = W,
         blocks = vapply(uni, function(u) ncol(u$scores), 0L),
         efun = lapply(uni, function(u) t(u$functions@X)), ksmooth = ks,
         univariate = lapply(uni, function(u) list(mu = u$mu@X, values = u$values,
                                  sigma2 = u$sigma2, npc = u$npc)))
  }
  # Fit the Fourier candidates once for STPCA.
  fcache <- lapply(dat$Y, function(Y) setNames(lapply(grid, function(K) .e4f_fourier(Y, K)), grid))
  fbic <- lapply(seq_len(d), function(j) sapply(grid, function(K) {
    f <- fcache[[j]][[as.character(K)]]
    T * log(rowSums((dat$Y[[j]] - f$coef %*% t(f$basis))^2) / T) + K * log(T)
  }))
  Kj <- vapply(fbic, function(b) grid[.e4f_bic_modal(b)], 0)
  st <- function(Ks) {
    ff <- lapply(seq_len(d), function(j) fcache[[j]][[as.character(Ks[j])]])
    # Centre the Fourier coefficients across regions before spatial eigenanalysis.
    A <- scale(do.call(cbind, lapply(ff, `[[`, "coef")), scale = FALSE)
    e <- eigen(helper$matrix_Moran(A, design$W0), symmetric = TRUE)
    list(values = e$values, vectors = e$vectors, C = A, W_sym = W,
         blocks = as.integer(Ks), efun = lapply(ff, `[[`, "basis"), ksmooth = Ks)
  }
  # Return the three mfasPCA and two STPCA specifications.
  out <- list(mfasPCA_PVE = mf(nb, pp), mfasPCA_BIC = mf(nb, pb),
              STPCA_BIC = st(Kj), mfasPCA_k15 = mf(rep(15, d), pf),
              STPCA_Kfix = st(rep(Kfix, d)))
  evidence <- list(grid = grid, covariance_bic = lapply(sel, `[[`, "bic"),
                   fpc_bic = dims, fourier_bic = fbic, eta = eta, kmax_bic = kmax_bic)
  for (m in names(out)) {
    out[[m]]$method <- m
    out[[m]]$selection <- evidence
    if (any(!is.finite(out[[m]]$values)) || length(out[[m]]$values) != ncol(out[[m]]$C))
      stop("Incomplete/nonfinite fitted spectrum: ", m)
  }
  out
}
