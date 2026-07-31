#' Gaussian kernel
#'
#' @param u Numeric vector.
#' @return Numeric vector of kernel values.
#' @importFrom stats dnorm
#' @keywords internal
kernel.g <- function(u){
  dnorm(u)
}