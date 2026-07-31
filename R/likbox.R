#' Negative profile log-likelihood for the Box-Cox transformation
#'
#' Computes the negative profile log-likelihood associated with a common
#' Box-Cox transformation parameter for two independent groups. Separate
#' linear regression models are fitted to the transformed responses using
#' the covariates specified for each group.
#'
#' @param h A numeric scalar representing the Box-Cox transformation
#'   parameter.
#' @param x A numeric vector containing the response values for group 1.
#'   All values must be strictly positive.
#' @param y A numeric vector containing the response values for group 2.
#'   All values must be strictly positive.
#' @param xz A data frame or object coercible to a data frame containing
#'   the covariates for group 1. Its number of rows must equal `length(x)`.
#' @param yz A data frame or object coercible to a data frame containing
#'   the covariates for group 2. Its number of rows must equal `length(y)`.
#'
#' @return A numeric scalar equal to the negative profile log-likelihood.
#'   The negative value is returned so that the Box-Cox parameter can be
#'   estimated by minimization using functions such as `optim()`.
#' @importFrom stats lm residuals
#' @keywords internal

likbox <- function(h, x, y, xz, yz) {
  
  # Sample sizes
  n <- length(x)
  m <- length(y)
  
  # Ensure that the covariates are stored as data frames
  xz <- as.data.frame(xz)
  yz <- as.data.frame(yz)
  
  # Apply the Box-Cox transformation.
  if (abs(h) < 1e-5) {
    xh <- log(x)
    yh <- log(y)
  } else {
    xh <- (x^h - 1) / h
    yh <- (y^h - 1) / h
  }
  
  # Fit separate linear regression models for the two groups
  model_x <- lm(xh ~ ., data = xz)
  model_y <- lm(yh ~ ., data = yz)
  
  # Compute the profile log-likelihood, including the Jacobian term
  log_likelihood <-
    -n / 2 * log(sum(residuals(model_x)^2) / n) -
    m / 2 * log(sum(residuals(model_y)^2) / m) +
    (h - 1) * (sum(log(x)) + sum(log(y)))
  
  # Return the negative value for numerical minimization
  return(-log_likelihood)
}