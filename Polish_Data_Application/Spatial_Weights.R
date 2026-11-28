# Spatial weight matrices for the Polish regional data.
# W1: Standard k-nearest neighbours (k = 4).
# W2: Symmetric k-nearest neighbours (k = 4).
# W3: Radial distance (mean + sample SD of lower-triangular distances).
# W4: Power distance (alpha = 2).
# W5: Exponential distance (alpha = 2; distance divided by mean distance).
# W6: Double-power distance (k = 3; same radius as W3).
# W7: Rook contiguity.
# W8: Shared-boundary length, row-standardised.
# W9: Inverse-distance times shared-boundary length, row-standardised.
# W3 and W8 are the main-text weights; all nine are used in the application.
# Construct proximity weights from the supplied data without altering the
# distance entries, including the asymmetric Lubuskie–Zachodniopomorskie pair.
# The estimator and Moran diagnostics apply their own normalisations.

matrix_W_dist <- function(MW,type=1,param=4)
{
  if (type==1)
  {
  N <- ncol(MW)
  MOW <- unlist(MW)
  MOW <- as.numeric(MOW)
  MOWS <- sort(MOW)
  MOWS <- unique(MOWS)
  MOWS <- MOWS[-1]
  W <- matrix(0,nrow=N,ncol=N)
  for (i in 1:N)
  {
    MOi <- as.numeric(MW[i,])
    MOiS <- sort(MOi)
    MOiS <- MOiS[-1]
    for (j in 1:N)
    {
      if (MW[i,j]<=MOiS[param]) W[i,j] <- 1
    }
  }
  for (i in 1:N) W[i,i] <- 0
  }
  if (type==2)
  {
    N <- ncol(MW)
    W <- matrix(0,nrow=N,ncol=N)
    for (i in 1:N)
    {
      MOi <- as.numeric(MW[i,])
      MOiS <- sort(MOi)
      MOiS <- MOiS[-1]
      for (j in 1:N)
      {
        if (MW[i,j]<=MOiS[param]) W[i,j] <- 1
      }
    }
    for (j in 1:N)
    {
      MOj <- as.numeric(MW[,j])
      MOjS <- sort(MOj)
      MOjS <- MOjS[-1]
      for (i in 1:N)
      {
        if (MW[i,j]<=MOjS[param]) W[i,j] <- 1
      }
    }
    for (i in 1:N) W[i,i] <- 0
  }
  if (type==3)
  {
    N <- ncol(MW)
    W <- matrix(0,nrow=N,ncol=N)
    # as.dist() uses the lower triangle; apply the radius to the original entries.
    MOL <- as.dist(MW)
    d <- mean(MOL)+sd(MOL)
    for (i in 1:N)
      for (j in 1:N)
      {
        if (MW[i,j]<=d) W[i,j] <- 1
      }
    for (i in 1:N) W[i,i] <- 0
  }
  if (type==4)
  {
    N <- ncol(MW)
    W <- matrix(0,nrow=N,ncol=N)
    for (i in 1:N)
      for (j in 1:N)
      {
        W[i,j] <- MW[i,j]^(-param)
      }
    for (i in 1:N) W[i,i] <- 0
  }
  if (type==5)
  {
    N <- ncol(MW)
    W <- matrix(0,nrow=N,ncol=N)
    MO <- matrix(0,nrow=N,ncol=N)
    suma <- sum(MW)/(N*(N-1))
    MO <- MW/suma
    for (i in 1:N)
      for (j in 1:N)
      {
        W[i,j] <- exp(-param*MO[i,j])
      }
    for (i in 1:N) W[i,i] <- 0
  }
  if (type==6)
  {
    N <- ncol(MW)
    W <- matrix(0,nrow=N,ncol=N)
    # as.dist() uses the lower triangle; apply the radius to the original entries.
    MOL <- as.dist(MW)
    d <- mean(MOL)+sd(MOL)
    for (i in 1:N)
      for (j in 1:N)
      {
        if (MW[i,j]<=d) W[i,j] <- (1-(MW[i,j]/d)^param)^param
      }
    for (i in 1:N) W[i,i] <- 0
  }
  return(W)
}

matrix_W_bound <- function(MW,type=1)
{
  if (type==1)
  {
    N <- ncol(MW)
    for (i in 1:N) MW[i,i] <- 0
    W <- matrix(0,nrow=N,ncol=N)
    for (i in 1:N)
    {
      for (j in 1:N)
      {
        if (MW[i,j]>0) W[i,j] <- 1
      }
    }
    for (i in 1:N) W[i,i] <- 0
  }
  if (type==2)
  {
    N <- ncol(MW)
    for (i in 1:N) MW[i,i] <- 0
    W <- matrix(0,nrow=N,ncol=N)
    for (i in 1:N)
    {
      for (j in 1:N)
      {
        W[i,j] <- MW[i,j]/sum(MW[i,])
      }
    }
    for (i in 1:N) W[i,i] <- 0
  }
  return(W)
}

matrix_W_dist_bound <- function(MWD,MWB)
{
  N <- ncol(MWD)
  MWP <- matrix(0,nrow=N,ncol=N)
  for (i in 1:N)
    for (j in 1:N)
    {
      MWP[i,j] <- MWD[i,j]^(-1)
    }
  for (i in 1:N) MWP[i,i] <- 0
  for (i in 1:N) MWB[i,i] <- 0
    W <- matrix(0,nrow=N,ncol=N)
    for (i in 1:N)
      for (j in 1:N)
      {
        W[i,j] <- (MWB[i,j]*MWP[i,j])/sum(MWB[i,]*MWP[i,])
      }
  for (i in 1:N) W[i,i] <- 0
  return(W)
}

weight_labels <- c(
  "Standard k-nearest neighbours (k = 4)",
  "Symmetric k-nearest neighbours (k = 4)",
  "Radial distance",
  "Power distance (alpha = 2)",
  "Exponential distance (alpha = 2)",
  "Double-power distance (k = 3)",
  "Rook contiguity",
  "Shared boundary",
  "Combined distance and boundary")

build_W <- function(kind, dist_PL, boundary_PL) {
  kind <- as.integer(kind)
  switch(
    as.character(kind),
    "1" = matrix_W_dist(dist_PL, type = 1, param = 4),          # kNN std
    "2" = matrix_W_dist(dist_PL, type = 2, param = 4),          # kNN sym
    "3" = matrix_W_dist(dist_PL, type = 3, param = 4),          # radial
    "4" = matrix_W_dist(dist_PL, type = 4, param = 2),          # power α = 2
    "5" = matrix_W_dist(dist_PL, type = 5, param = 2),          # exp α = 2
    "6" = matrix_W_dist(dist_PL, type = 6, param = 3),          # double-power k = 3
    "7" = matrix_W_bound(boundary_PL, type = 1),                # rook
    "8" = matrix_W_bound(boundary_PL, type = 2),                # shared-boundary
    "9" = matrix_W_dist_bound(dist_PL, boundary_PL),            # combined
    stop("Unknown W_KIND = ", kind)
  )
}
