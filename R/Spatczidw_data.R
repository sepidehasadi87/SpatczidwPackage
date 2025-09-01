
#' @title Generate Spatial Zero-Inflated Discrete weibull Survival Data
#' @description package to generate survival data from right-censored zero- inflated Discrete weibull  model with spatial correlation
#' @name SpatczidwPackage
#' @param L The number of layers (spatial units).
#' @param nL A vector specifying the number of observations per layer.
#' @param beta A parameter for the model.
#' @param X A design matrix of covariates.
#' @param A An adjacency matrix representing spatial relationships.
#' @param alpha.real Coefficients for the logistic regression.
#' @param gamma.real Coefficients for the linear predictor.
#' @param SIGMA0 Covariance matrix for spatial effects.
#' @param s A small value for adjusting the spatial adjacency matrix.
#' @return A list containing the generated data.
#' @export
#'
#' @examples
#' L0 <- 2
#' nL0 <- c(50, 50)
#' X <- cbind(1, rbinom(100, 1, 0.2), rnorm(100))
#' A <- matrix(diag(2), 2, 2)
#' DATA <- Spatczidw_data(L = L0, nL = nL0, beta = 1.2, X = X, A = A)
#'
Spatczidw_data <- function(L, nL, beta, X, A, alpha.real = c(-2, 0.5, 0.3), gamma.real = c(1, 1.5, -0.2),
                           SIGMA0 = matrix(c(4,4,4,16), 2, 2), s = 1.38761e-16) {

  # Number of observations
  n <- sum(nL)

  # Calculate q, pi, and other components based on the provided X
  q <- exp(-exp(X %*% alpha.real))
  pi <- (1 + exp(-X %*% gamma.real))^-1
  pi <- sapply(1:n, function(i) max(0.01, min(0.99, pi[i])))

  # Generate negative binomial response variable y0
  y0 <- rnbinom(n, mu = 4.3, size = 1.42)
  y1 <- matrix(y0, nrow = 2)
  C <- round(quantile(y1, probs = 0.93))

  # Adjust values in y1
  for (jj in 1:n) {
    y1[jj] <- min(C, y1[jj])
  }

  U <- runif(n)
  y <- matrix(ifelse(U > pi, 0, y1), nrow = L)
  delta <- matrix(ifelse(y >= C, 1, 0), nrow = L)
  J <- matrix(ifelse(y == 0, 1, 0), nrow = L)

  # Reshape X for each layer
  XX <- array(NA, c(nL[1], ncol(X), L))
  for (ii in 1:L) {
    XX[,,ii] <- X[(nL[ii] * ii - nL[ii] + 1):(nL[ii] * ii),]
  }

  # Construct adjacency matrix A and its components
  m <- apply(A, 1, sum) # Number of neighbors
  Q <- diag(m) - s * A
  MA <- ginv(t(Q) %*% Q) %*% t(A)

  # Covariance for spatial effects
  covPHI <- solve(Q) %x% SIGMA0

  # Simulate spatial effects PHI0 using the rtmvnorm function from tmvtnorm package
  PHI0 <- rtmvnorm(n = 1, sigma = covPHI)  # This is now working
  PHI <- matrix(PHI0, ncol = 2, nrow = L, byrow = TRUE)

  # Extract spatial effects
  PHI1 <- PHI[, 1]
  PHI2 <- PHI[, 2]

  # Return list of all generated data
  return(list(n = n, m = m, MA = MA, y0 = y0, y = y, C = C, delta = delta, J = J, XX = XX, covPHI = covPHI, PHI0 = PHI0, PHI1 = PHI1, PHI2 = PHI2, PHI = PHI, Q = Q))
}

