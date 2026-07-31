#' Epanechnikov kernel density estimator
#'
#' @param data Numeric vector of observations.
#' @param points Numeric vector of evaluation points.
#' @param h Numeric bandwidth.
#' @return Numeric vector of density estimates.
#' @keywords internal

kernel.e.density <- function(data,points,h){
  ndata <- length(data)
  npoints <- length(points)
  matk <-  kernel.e((points%*%t(rep(1,ndata))-t(data%*%t(rep(1,npoints))))/h)
  as.vector((matk%*%rep(1,ndata))/(ndata*h))
}