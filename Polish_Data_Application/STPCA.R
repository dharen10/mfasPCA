# Data preparation and the Fourier-based STPCA comparator.
# STPCA follows Krzyśko et al. (2024), as implemented in the supplied code.
# Source Functions.R first to load the packages used by these functions.

# Rescale each indicator separately across regions at each observed year.
data_rang <- function(data)
{
  p <- length(data)
  data_rang <- list()
  k <- nrow(data[[1]])
  l <- ncol(data[[1]])
  pom <- matrix(0,nrow=k,ncol=l)
  for (i in 1:p)
  {
    for (j in 1:k)
    {
      a <- min(data[[i]][j,])
      b <- max(data[[i]][j,])
      for (m in 1:l) pom[j,m] <- (6/(b-a))*data[[i]][j,m]+(b-7*a)/(b-a)
    }
    rownames(pom) <- rownames(data[[1]])
    colnames(pom) <- colnames(data[[1]])
    data_rang[[i]] <- pom
  }
  return(data_rang)
}

# Fit K Fourier functions to each curve on the original half-step grid.
matrix_A <- function(Data,K=5)
{
  p <- length(Data)
  T <- dim(Data[[1]])[1]
  time <- (1:T)-0.5
  A <- NULL
  for (i in 1:p)
  {
    dane <- Data[[i]]
    baza <- create.fourier.basis(c(0,T),K)
    danefd <- smooth.basis(time, dane, baza)
    X <- danefd$fd
    C <- X$coefs
    C <- t(C)
    A <- cbind(A,C)
  }
  return(A)
}

# Sign-specific spectral percentages.
matrix_M <- function(MS,K=4,param=NULL)
{
  M <- matrix(0,ncol=2,nrow=K)
  zw_S <- eigen(MS) 
  wart <- zw_S$values
  if (is.null(param))
  {
    suma <- sum(wart)
    for (i in 1:K)
    {
      M[i,1] <- wart[i]/suma
      M[i,2] <- sum(wart[1:i])/suma
    }
    rownames(M) <- 1:K
  }
  else if (param=='plus')
  {
    suma <- sum(wart[wart>0])
    for (i in 1:K)
    {
      M[i,1] <- wart[i]/suma
      M[i,2] <- sum(wart[1:i])/suma
    }
    rownames(M) <- 1:K
  }
  else if (param=='minus')
  {
    suma <- sum(wart[wart<0])
    n <- length(wart)
    for (i in n:(n-K+1))
    {
      M[n-i+1,1] <- wart[i]/suma
      M[n-i+1,2] <- sum(wart[n:i])/suma
    }
    rownames(M) <- n:(n-K+1)
  }
  M <- M*100
  colnames(M) <- c("Proportion","Cumulative")
  return(M) 
}

matrix_M_F <- function(MS,K=4,param=NULL)
{
  M <- matrix(0,ncol=2,nrow=K)
  wart <- MS
  if (is.null(param))
  {
    suma <- sum(wart)
    for (i in 1:K)
    {
      M[i,1] <- wart[i]/suma
      M[i,2] <- sum(wart[1:i])/suma
    }
    rownames(M) <- 1:K
  }
  else if (param=='plus')
  {
    suma <- sum(wart[wart>0])
    for (i in 1:K)
    {
      M[i,1] <- wart[i]/suma
      M[i,2] <- sum(wart[1:i])/suma
    }
    rownames(M) <- 1:K
  }
  else if (param=='minus')
  {
    suma <- sum(wart[wart<0])
    n <- length(wart)
    for (i in n:(n-K+1))
    {
      M[n-i+1,1] <- wart[i]/suma
      M[n-i+1,2] <- sum(wart[n:i])/suma
    }
    rownames(M) <- n:(n-K+1)
  }
  M <- M*100
  colnames(M) <- c("Proportion","Cumulative")
  return(M) 
}

# Spatial quadratic form: A must already be centred across regions.
matrix_Moran <- function(MA,MW)
{
  W <- MW
  W <- (1/2)*(W+t(W))
  W <- W/sum(W)
  E <- t(MA)%*%W%*%MA
  return(E)
}
