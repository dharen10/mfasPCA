# Multivariate functional areal spatial principal component analysis (mfasPCA).
# PACE-based preliminary estimation is adapted from the MFPCA package;
# see Yao, Müller and Wang (2005) and Ramsay and Silverman (2005), Chapter 8.
# The estimator below is taken from Functions_2026_AUTHORITATIVE.R.
# W is symmetrised and globally normalised before the preliminary fits.
# The fitted reference is estimated from WY, not the regional mean of Y.

library(fda)
library(ggplot2)
library(ggthemes)
library(sf)
library(dplyr)
library(funData)
library(refund)
library(MFPCA)

# Preliminary smoothing, quadrature eigenproblem and regularised scores.
.PACE_S <- function(X, Y, W, Y.pred = NULL, nbasis = 10, pve = 0.99, npc = NULL, makePD = FALSE, cov.weight.type = "none")
{
  if (is.null(Y.pred))
    Y.pred = Y
  D = NCOL(Y)
  if(D != length(X)) # check if number of observation points in X & Y are identical
    stop("different number of (potential) observation points differs in X and Y!")
  I = NROW(Y)
  I.pred = NROW(Y.pred)
  d.vec = rep(X, each = I) # use given X-values for estimation of mu
  
  # W is assumed to have already been symmetrised and globally normalised 
  # before being passed to .PACE_S() 
  Y.weight = W %*% Y
  
  gam0 = mgcv::gam(as.vector(Y.weight) ~ s(d.vec, k = nbasis))
  mu = mgcv::predict.gam(gam0, newdata = data.frame(d.vec = X))
  Y.tilde = Y - matrix(mu, I, D, byrow = TRUE)
  cov.sum = cov.count = cov.mean = matrix(0, D, D)
  for (i in seq_len(I)) {
    obs.points = which(!is.na(Y.weight[i, ]))
    cov.count[obs.points, obs.points] = cov.count[obs.points, obs.points] + 1
    cov.sum[obs.points, obs.points] = cov.sum[obs.points, obs.points] + tcrossprod(Y.tilde[i, obs.points])
  }
  G.0 = ifelse(cov.count == 0, NA, cov.sum/cov.count)
  
  diag.G0 = diag(G.0)
  diag(G.0) = NA
  row.vec = rep(X, each = D) # use given X-values
  col.vec = rep(X, D) # use given X-values
  cov.weights <- switch(cov.weight.type,
                        none = rep(1, D^2),
                        counts = as.vector(cov.count),
                        stop("cov.weight.type ", cov.weight.type, " unknown in smooth covariance estimation"))
  
  npc.0 = matrix(mgcv::predict.gam(mgcv::gam(as.vector(G.0)~te(row.vec, col.vec, k = nbasis), weights = cov.weights),
                                   newdata = data.frame(row.vec = row.vec, col.vec = col.vec)), D, D)
  npc.0 = (npc.0 + t(npc.0))/2
  # no extra-option (useSymm) as in fpca.sc-method
  if (makePD) { # see fpca.sc
    npc.0 <- {
      tmp <- Matrix::nearPD(npc.0, corr = FALSE, keepDiag = FALSE,
                            do2eigen = TRUE, trace = options()$verbose)
      as.matrix(tmp$mat)
    }
  }
  
  ### numerical integration for calculation of eigenvalues (see Ramsay & Silverman, Chapter 8)
  w <- funData::.intWeights(X, method = "trapezoidal")
  Wsqrt <- diag(sqrt(w))
  Winvsqrt <- diag(1/(sqrt(w)))
  V <- Wsqrt %*% npc.0 %*% Wsqrt
  evalues = eigen(V, symmetric = TRUE, only.values = TRUE)$values
  ###
  evalues = replace(evalues, which(evalues <= 0), 0)
  
  npc = ifelse(is.null(npc), min(which(cumsum(evalues)/sum(evalues) > pve)), npc)
  efunctions = matrix(Winvsqrt%*%eigen(V, symmetric = TRUE)$vectors[, seq(len = npc)], nrow = D, ncol = npc)
  evalues = eigen(V, symmetric = TRUE, only.values = TRUE)$values[seq_len(npc)]  # use correct matrix for eigenvalue problem
  cov.hat = efunctions %*% tcrossprod(diag(evalues, nrow = npc, ncol = npc), efunctions)
  ### numerical integration for estimation of sigma2
  T.len <- X[D] - X[1] # total interval length
  T1.min <- min(which(X >= X[1] + 0.25*T.len)) # left bound of narrower interval T1
  T1.max <- max(which(X <= X[D] - 0.25*T.len)) # right bound of narrower interval T1
  DIAG = (diag.G0 - diag(cov.hat))[T1.min :T1.max] # function values
  # weights
  w <- funData::.intWeights(X[T1.min:T1.max], method = "trapezoidal")
  sigma2 <- max(1/(X[T1.max]-X[T1.min]) * sum(DIAG*w, na.rm = TRUE), 0) #max(1/T.len * sum(DIAG*w), 0)
  ####
  D.inv = diag(1/evalues, nrow = npc, ncol = npc)
  Z = efunctions
  Y.tilde = Y.pred - matrix(mu, I.pred, D, byrow = TRUE)
  fit = matrix(0, nrow = I.pred, ncol = D)
  scores = matrix(NA, nrow = I.pred, ncol = npc)
  # no calculation of confidence bands, no variance matrix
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
                  "npc", "sigma2") # add sigma2 to output
  ret = lapply(seq_len(length(ret.objects)), function(u) get(ret.objects[u]))
  names(ret) = ret.objects
  ret$estVar <- diag(cov.hat)
  return(ret)
}

#' Univariate spatial functional principal component analysis by smoothed covariance
#' 
#' This function calculates a univariate functional principal components 
#' analysis by smoothed covariance based on code from PACE (package MFPCA). 
#' This function works only for univariate functional data observed on one-dimensional domains.
#'
#' funDataObject:  An object of class funData or irregFunData 
#' of the funData package containing the functional data observed, for which the functional
#' principal component analysis is calculated. If the data is sampled irregularly (i.e. of class
#' irregFunData), funDataObject is transformed to a funData object first.
#' The other arguments are the same as for the .PACE_S function.
PACE_S <- function(funDataObject,W, predData = NULL, nbasis = 10, pve = 0.99, npc = NULL, makePD = FALSE, cov.weight.type = "none")
{
  # check inputs
  if(! class(funDataObject) %in% c("funData", "irregFunData"))
    stop("Parameter 'funDataObject' must be a funData or irregFunData object.")
  if(dimSupp(funDataObject) != 1)
    stop("PACE_S: Implemented only for funData objects with one-dimensional support.")
  if(methods::is(funDataObject, "irregFunData")) # for irregular functional data, use funData representation
    funDataObject <- as.funData(funDataObject)
  
  if(is.null(predData))
    Y.pred = NULL # use only funDataObject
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
  
  
  res <- .PACE_S(X = funDataObject@argvals[[1]], funDataObject@X, W,Y.pred = Y.pred,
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

# Joint spatial eigenanalysis of the stacked preliminary scores.
mfasPCA <- function(mData,W,J,fit = TRUE) 
{
  # number of components
  p <- length(mData)
  # number of observations
  N <- nObs(mData)
  
  
  
  #creating empty lists
  mylist <- list() 
  Function_pr <- list()
  moy <- list()
  
  ##weight matrix
  W <- (1/2)*(W+t(W))
  W <- W/sum(W)
  
  # Univariate FPCA 
  for (j in seq_len(p)) {
    FPCA_univ = PACE_S(funDataObject=mData[[j]], W, predData = NULL, nbasis = 15, pve = 0.99, npc = NULL, makePD = FALSE, cov.weight.type = "none")
    mylist[[j]] <- FPCA_univ[["scores"]]    # put all scores in the list
    Function_pr[[j]] <- FPCA_univ[["functions"]]
    moy[[j]] <- FPCA_univ[["mu"]]
  }
  Xi <- do.call("cbind",mylist) # combine all scores
  
  
  Pmax <- vapply(mylist, function(x){dim(x)[2]}, FUN.VALUE = 0)
  
  
  # calculation of mean function
  
  m <- multiFunData(do.call("list", moy))
  
  # Multivariate FPCA
  if(J > sum(Pmax)) ###
  {
    J <- sum(Pmax)###
    warning("Function mfasPCA: total number of univariate basis functions is smaller than given J. J was set to ", sum(Pmax), ".")
  } 
  
  
  Z <- t(Xi)%*%W%*%Xi
  
  
  e <- eigen(Z)                     # calculation of PCA on scores
  
  values <- Re(e$values[seq_len(J)])
  vectors <- Re(e$vectors[,seq_len(J)])
  
  ### Calculate eigenfunctions 
  PmaxCum <- cumsum(c(0,Pmax))
  Fp <- list()
  for(j in seq_len(p)) { 
    Tt <- mData[[j]]@argvals[[1]]
    vec  <- t(vectors)
    V = as.matrix(vec[ ,PmaxCum[j]+seq_len(Pmax[j])])
    FUNC <- Function_pr[[j]]
    Fp[[j]] =univExpansion(type = "default", scores =V, functions = FUNC)
  } 
  
  multiFuns <- multiFunData(do.call("list",Fp))
  
  
  ### Calculate scores
  scores <- Xi %*% vectors
  
  
  # Calculate the fitted multivariate data
  if(fit){
    univExp <- list()
    for(j in seq_len(p)) { 
      univExp[[j]] = univExpansion(type = "default", scores = scores, functions = multiFuns[[j]]) 
    } 
    
    Xfit <- m + multiFunData(do.call("list", univExp))
    names(Xfit) <- names(mData)
  }
  #create the list of the output
  res <- list(values = values,
              functions = multiFuns,
              scores = scores,
              vectors = vectors,
              argval = lapply(1:p, function(i) mData[[i]]@argvals[[1]]),
              meanFunction=m,
              fit = Xfit,
              MaxP = Pmax, mylistX=mylist,Function_proj=Function_pr,
              # --- quantities returned for use in permutation routines ---
              # Stacked univariate FPC score matrix used in the mfasPCA eigenanalysis
              # Rows correspond to regions; columns correspond to retained univariate
              # FPC scores across all variables.
              #
              # X is used to form the mfasPCA matrix:
              # Z = X' W_used X
              #
              # C is retained as a duplicate name because some permutation routines call object$C.
              X      = Xi,
              C      = Xi,
              
              # Spatial weight matrix actually used in mfasPCA:
              # symmetrised and globally normalised before the eigenanalysis.
              W_used = W,
              W_s    = W)
  return(res)
}
