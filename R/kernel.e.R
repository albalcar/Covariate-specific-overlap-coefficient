#' Epanechnikov kernel
#'
#' @param u Numeric vector.
#' @return Numeric vector of kernel values.
#' @keywords internal

 kernel.e <- function(u){
3/4*(1-u^2)*(u<1)*(u>-1)
}