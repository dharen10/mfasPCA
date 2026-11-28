# Spatial-functional estimation functions used in the simulation study.
# Extracted from Function_sim_spatial_20_5_26(20261031-233011).R.
# The PACE routines are adapted from the MFPCA package and fpca.sc in refund.
# References: Happ (2021, MFPCA package); Di et al. (2009, Annals of Applied
# Statistics, 3, 458–488); Yao, Müller and Wang (2005, JASA, 100, 577–590).
# See Ramsay and Silverman (2005), Chapter 8, for the quadrature eigenproblem.


# Trapezoidal integration weights for a one-dimensional grid.
.intWeights_trap <- function(x) {
  n <- length(x)
  if (n < 2) stop("Need at least two points for trapezoidal weights.")
  w <- numeric(n)
  dx <- diff(x)
  w[1] <- dx[1] / 2
  w[n] <- dx[n-1] / 2
  if (n > 2) w[2:(n-1)] <- (dx[1:(n-2)] + dx[2:(n-1)]) / 2
  w
}


# Order the grid; reject duplicate grid points.
.enforce_strict_grid <- function(X, Y = NULL, Ypred = NULL, name = "X") {
  o <- order(X)
  Xs <- X[o]
  if (any(diff(Xs) <= 0)) {
    stop(sprintf("%s must be strictly increasing with no duplicates.", name))
  }
  if (!is.null(Y))     Y     <- Y[, o, drop = FALSE]
  if (!is.null(Ypred)) Ypred <- Ypred[, o, drop = FALSE]
  list(X = Xs, Y = Y, Ypred = Ypred)
}


# Preliminary univariate spatial-functional PCA. Rows of Y are regions.
.PACE_S <- function(X, Y, W, Y.pred = NULL, nbasis = 10, pve = 0.99, npc = NULL, makePD = FALSE, cov.weight.type = "none")
{
  if (is.null(Y.pred))
    Y.pred = Y
  D = NCOL(Y)
  if(D != length(X))
    stop("different number of (potential) observation points differs in X and Y!")
  I = NROW(Y)
  I.pred = NROW(Y.pred)

  # Order the grid and the corresponding observation columns.
  grid <- .enforce_strict_grid(X, Y, Y.pred, "X")
  X      <- grid$X
  Y      <- grid$Y
  Y.pred <- grid$Ypred

  d.vec <- rep(X, each = I)

  # Estimate the reference from spatially weighted observations.
  # W has already been symmetrised and globally normalised.
  Y.weight = W %*% Y
  gam0 = mgcv::gam(as.vector(Y.weight) ~ s(d.vec, k = nbasis))
  mu = mgcv::predict.gam(gam0, newdata = data.frame(d.vec = X))
  # Form residual second moments about the fitted reference.
  Y.tilde = Y - matrix(mu, I, D, byrow = TRUE)
  cov.sum = cov.count = cov.mean = matrix(0, D, D)
  for (i in seq_len(I)) {
    obs.points = which(!is.na(Y.weight[i, ]))
    cov.count[obs.points, obs.points] = cov.count[obs.points, obs.points] + 1
    cov.sum[obs.points, obs.points] = cov.sum[obs.points, obs.points] + tcrossprod(Y.tilde[i, obs.points])
  }
  G.0 = ifelse(cov.count == 0, NA, cov.sum/cov.count)
  # Smooth the off-diagonal second moments.
  diag.G0 = diag(G.0)
  diag(G.0) = NA
  row.vec = rep(X, each = D)
  col.vec = rep(X, D)
  cov.weights <- switch(cov.weight.type,
                        none = rep(1, D^2),
                        counts = as.vector(cov.count),
                        stop("cov.weight.type ", cov.weight.type, " unknown in smooth covariance estimation"))

  npc.0 = matrix(mgcv::predict.gam(mgcv::gam(as.vector(G.0)~te(row.vec, col.vec, k = nbasis), weights = cov.weights),
                                   newdata = data.frame(row.vec = row.vec, col.vec = col.vec)), D, D)
  npc.0 = (npc.0 + t(npc.0))/2

  if (makePD) {
    npc.0 <- {
      tmp <- Matrix::nearPD(npc.0, corr = FALSE, keepDiag = FALSE,
                            do2eigen = TRUE, trace = options()$verbose)
      as.matrix(tmp$mat)
    }
  }

  # Use trapezoidal quadrature in the preliminary eigenproblem.
  w <- .intWeights_trap(X)
  Wsqrt <- diag(sqrt(w))
  Winvsqrt <- diag(1 / sqrt(w))
  V <- Wsqrt %*% npc.0 %*% Wsqrt

  # Retain the nonnegative part of the preliminary spectrum.
  ev <- eigen(V, symmetric = TRUE)
  evals_all <- pmax(Re(ev$values), 0)

  # Select the preliminary dimension unless npc is supplied.
  if (is.null(npc)) {
    sume <- sum(evals_all)
    if (sume <= .Machine$double.eps) {
      npc <- 1L
    } else {
      idx <- which(cumsum(evals_all) / sume > pve)
      npc <- if (length(idx)) min(idx) else length(evals_all)
    }
  }
  npc <- max(1L, min(length(evals_all), as.integer(npc)))

  vecs <- Re(ev$vectors)[, seq_len(npc), drop = FALSE]
  efunctions <- Winvsqrt %*% vecs
  evalues    <- evals_all[seq_len(npc)]

  cov.hat <- efunctions %*% diag(evalues, nrow = npc, ncol = npc) %*% t(efunctions)

  # Estimate measurement-error variance on the central half of the grid.
  T.len <- X[D] - X[1]
  T1.min <- min(which(X >= X[1] + 0.25 * T.len))
  T1.max <- max(which(X <= X[D] - 0.25 * T.len))
  DIAG <- (diag.G0 - diag(cov.hat))[T1.min:T1.max]
  w <- .intWeights_trap(X[T1.min:T1.max])
  sigma2 <- max(1 / (X[T1.max] - X[T1.min]) * sum(DIAG * w, na.rm = TRUE), 0)

  # Set inverse eigenvalues to zero at or below the simulation tolerance.
  tol <- max(.Machine$double.eps, 1e-12)
  inv_eval <- ifelse(evalues > tol, 1 / evalues, 0)
  D.inv <- diag(inv_eval, nrow = npc, ncol = npc)

  Z <- efunctions

  # Estimate regularised scores and reconstruct the curves.
  Y.tilde = Y.pred - matrix(mu, I.pred, D, byrow = TRUE)
  fit = matrix(0, nrow = I.pred, ncol = D)
  scores = matrix(NA, nrow = I.pred, ncol = npc)

  for (i.subj in seq_len(I.pred)) {
    obs.points = which(!is.na(Y.pred[i.subj, ]))
    if (sigma2 == 0 & length(obs.points) < npc) {
      stop("Measurement error estimated to be zero and there are fewer observed points than PCs; scores cannot be estimated.")
    }
    Zcur = matrix(Z[obs.points, ], nrow = length(obs.points),
                  ncol = dim(Z)[2])
    ZtZ_sD.inv = solve(crossprod(Zcur) + sigma2 * D.inv)
    scores[i.subj, ] = ZtZ_sD.inv %*% crossprod(Zcur, Y.tilde[i.subj, obs.points])
    fit[i.subj, ] = t(as.matrix(mu)) + tcrossprod(scores[i.subj, ], efunctions)
  }
  ret.objects = c("fit", "scores", "mu", "efunctions", "evalues",
                  "npc", "sigma2")
  ret = lapply(seq_len(length(ret.objects)), function(u) get(ret.objects[u]))
  names(ret) = ret.objects
  ret$estVar <- diag(cov.hat)
  return(ret)
}


# Interface for functional data objects on a one-dimensional domain.
PACE_S <- function(funDataObject, W, predData = NULL, nbasis = 10, pve = 0.99, npc = NULL, makePD = FALSE, cov.weight.type = "none")
{

  if(! class(funDataObject) %in% c("funData", "irregFunData"))
    stop("Parameter 'funDataObject' must be a funData or irregFunData object.")
  if(dimSupp(funDataObject) != 1)
    stop("PACE_S: Implemented only for funData objects with one-dimensional support.")
  if(methods::is(funDataObject, "irregFunData"))
    funDataObject <- as.funData(funDataObject)

  if(is.null(predData))
    Y.pred = NULL
  else
  {
    if(!isTRUE(all.equal(funDataObject@argvals, predData@argvals)))
      stop("PACE_S: funDataObject and predData must be defined on the same domains!")

    Y.pred = predData@X
  }

  if(!all(is.numeric(nbasis), length(nbasis) == 1, nbasis > 0))
    stop("Parameter 'nbasis' must be passed as a number > 0.")

  if(!all(is.numeric(pve), length(pve) == 1, 0 <= pve, pve <= 1))
    stop("Parameter 'pve' must be passed as a number between 0 and 1.")

  if(!is.null(npc) & !all(is.numeric(npc), length(npc) == 1, npc > 0))
    stop("Parameter 'npc' must be either NULL or passed as a number > 0.")

  if(!is.logical(makePD))
    stop("Parameter 'makePD' must be passed as a logical.")

  if(!is.character(cov.weight.type))
    stop("Parameter 'cov.weight.type' must be passed as a character.")

  res <- .PACE_S(X = funDataObject@argvals[[1]], funDataObject@X, W, Y.pred = Y.pred,
                   nbasis = nbasis, pve = pve, npc = npc, makePD = makePD,
                   cov.weight.type = cov.weight.type)

  return(list(mu = funData(funDataObject@argvals, matrix(res$mu, nrow = 1)),
              values = res$evalues,
              functions = funData(funDataObject@argvals, t(res$efunctions)),
              scores = res$scores,
              fit = funData(funDataObject@argvals, res$fit),
              npc = res$npc,
              sigma2 = res$sigma2,
              estVar = funData(funDataObject@argvals, matrix(res$estVar, nrow = 1))
  ))
}


# Spatial quadratic form for the STPCA coefficients.
matrix_Moran <- function(MA,MW)
{
  W <- MW
  W <- (1/2)*(W+t(W))
  W <- W/sum(W)
  E <- t(MA)%*%W%*%MA
  return(E)
}
