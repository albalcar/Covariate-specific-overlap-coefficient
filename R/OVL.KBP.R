#' Kernel-based percentile bootstrap confidence intervals for the covariate-specific OVL
#'
#' Estimates the covariate-specific overlap coefficient using kernel density
#' estimators and constructs pointwise percentile bootstrap confidence
#' intervals.
#'
#' @param x Numeric vector containing the response values from the first group.
#' @param y Numeric vector containing the response values from the second group.
#' @param xz Numeric vector, matrix, or data frame containing the covariates for
#'   the first group.
#' @param yz Numeric vector, matrix, or data frame containing the covariates for
#'   the second group.
#' @param z0 Numeric vector, matrix, or data frame containing the covariate
#'   values at which the OVL is estimated.
#' @param alpha Significance level used to construct the confidence intervals.
#' @param B Number of bootstrap samples.
#' @param k Kernel used for density estimation. If \code{k = 1}, the Gaussian
#'   kernel is used; otherwise, the Epanechnikov kernel is used.
#' @param h Bandwidth selection method. If \code{h = 1}, smoothed
#'   cross-validation is used; otherwise, the normal-scale rule is used.
#' @param nn Numeric vector of length four containing the nearest-neighbour
#'   fractions used to estimate the two conditional means and variances,
#'   respectively.
#' @param kernel Kernel used by \code{\link[locfit]{locfit}}.
#' @param max_grid Maximum number of grid points used for numerical integration.
#'
#' @return A list containing:
#' \describe{
#'   \item{OVL}{Estimated covariate-specific overlap coefficients.}
#'   \item{IC1}{Lower limits of the percentile bootstrap confidence intervals.}
#'   \item{IC2}{Upper limits of the percentile bootstrap confidence intervals.}
#'   \item{z0}{Covariate values at which the OVL was estimated.}
#'   \item{mu1_est}{Estimated conditional mean for the first group.}
#'   \item{mu2_est}{Estimated conditional mean for the second group.}
#'   \item{sigma1_est}{Estimated conditional variance for the first group.}
#'   \item{sigma2_est}{Estimated conditional variance for the second group.}
#'   \item{nulos}{Number of missing bootstrap estimates at each covariate value.}
#' }
#'
#' @importFrom locfit locfit lp
#' @importFrom stats as.formula predict quantile sd
#'
#' @export

OVL.KBP.locfit <- function(x, y, xz, yz, z0, alpha = 0.05, B = 100, k = 1, h = 1, nn = c(0.7,0.7,0.7,0.7), kernel = "epach", max_grid = 1000) {
  z0 <- as.data.frame(z0)
  n1 <- length(x)
  n2 <- length(y)
  nz <- nrow(z0)
  
  xz <- as.data.frame(xz)
  yz <- as.data.frame(yz)
  names(xz) <- names(yz) <- names(z0) <- paste0("z", seq_len(ncol(xz)))
  lp_cov <- paste(names(xz), collapse = ", ")
  
  form_mu1 <- as.formula(paste0("x ~ lp(", lp_cov, ", deg = 1, nn = ", nn[1], ")"))
  form_mu2 <- as.formula(paste0("y ~ lp(", lp_cov, ", deg = 1, nn = ", nn[2], ")"))
  
  fit_mu1 <- locfit(form_mu1, data = data.frame(x = x, xz), kern = kernel)
  fit_mu2 <- locfit(form_mu2, data = data.frame(y = y, yz), kern = kernel)
  mu1_z <- predict(fit_mu1, newdata = xz)
  mu2_z <- predict(fit_mu2, newdata = yz)
  
  res1 <- x - mu1_z
  res2 <- y - mu2_z
  
  resid1_sq <- (x - mu1_z)^2
  resid2_sq <- (y-mu2_z)^2
  
  form_var1 <- as.formula(paste0("resid1_sq ~ lp(", lp_cov, ", deg = 1, nn = ", nn[3], ")"))
  
  form_var2 <- as.formula(paste0("resid2_sq ~ lp(", lp_cov, ", deg = 1, nn = ", nn[4], ")"))
  
  fit_var1 <- locfit(form_var1, data = data.frame(resid1_sq = resid1_sq, xz), kern = kernel)
  
  fit_var2 <- locfit(form_var2, data = data.frame(resid2_sq = resid2_sq, yz), kern = kernel)
  
  var1_z <- predict(fit_var1, newdata = xz)
  var2_z <- predict(fit_var2, newdata = yz)
  
  eps1 <- res1 / sqrt(pmax(var1_z, 1e-5))
  eps2 <- res2 / sqrt(pmax(var2_z, 1e-5))
  
  OVL <- numeric(nz)
  OVL_ib <- matrix(NA, nrow = B, ncol = nz)
  nulos <- numeric(nz)
  mu1_hat <- predict(fit_mu1, newdata = z0)
  mu2_hat <- predict(fit_mu2, newdata = z0)
  var1_hat <- pmax(predict(fit_var1, newdata = z0), 1e-5)
  var2_hat <- pmax(predict(fit_var2, newdata = z0), 1e-5)
  hx <- numeric(nz)
  hy <- numeric(nz)
  
  for (i in 1:nz) {
    
    x_std <- mu1_hat[i] + sqrt(var1_hat[i]) * eps1
    y_std <- mu2_hat[i] + sqrt(var2_hat[i]) * eps2
    
    hx[i] <- if (h == 1) {ks::hscv(x_std)} else {(4/3)^(1/5) * sd(x_std) * n1^-0.2}
    
    hy[i] <- if (h == 1) {ks::hscv(y_std)} else {(4/3)^(1/5) * sd(y_std) * n2^-0.2}
    
    gridxy <- seq(min(c(x_std, y_std)), max(c(x_std, y_std)), length.out = min(5 * (n1 + n2), max_grid))
    fkx <- if (k == 1) kernel.g.density(x_std, gridxy, hx[i]) else kernel.e.density(x_std, gridxy, hx[i])
    fky <- if (k == 1) kernel.g.density(y_std, gridxy, hy[i]) else kernel.e.density(y_std, gridxy, hy[i])
    ff <- pmin(fkx, fky)
    OVL[i] <- sum(ff) * (gridxy[2] - gridxy[1])
  }
  
  for (b in 1:B) {
    ind_x <- sample(1:length(x), replace = TRUE)
    ind_y <- sample(1:length(y), replace = TRUE)
    
    xb <- x[ind_x]
    yb <- y[ind_y]
    
    xzb <- xz[ind_x, , drop =F]
    yzb <- yz[ind_y, , drop =F]
    
    fitb_mu1 <- locfit(form_mu1,data = data.frame(x = xb, xzb),kern = kernel)
    
    fitb_mu2 <- locfit(form_mu2,data = data.frame(y = yb, yzb),kern = kernel)
    
    mb1 <- predict(fitb_mu1, newdata = xzb)
    mb2 <- predict(fitb_mu2, newdata = yzb)
    
    rb1 <- xb - mb1
    rb2 <- yb - mb2
    
    res1b_sq <- (xb - mb1)^2
    res2b_sq <- (yb - mb2)^2
    
    fitb_var1 <- locfit(form_var1, data = data.frame(resid1_sq = res1b_sq, xzb),kern = kernel)
    
    fitb_var2 <- locfit(form_var2, data = data.frame(resid2_sq = res2b_sq, yzb), kern = kernel)
    
    vb1 <- predict(fitb_var1, newdata = xzb)
    vb2 <- predict(fitb_var2, newdata = yzb)
    
    epsb1 <- rb1 / sqrt(pmax(vb1, 1e-5))
    epsb2 <- rb2 / sqrt(pmax(vb2, 1e-5))
    
    m1 <- predict(fitb_mu1, newdata = z0)
    m2 <- predict(fitb_mu2, newdata = z0)
    v1 <- pmax(predict(fitb_var1, newdata = z0), 1e-5)
    v2 <- pmax(predict(fitb_var2, newdata = z0), 1e-5)
    
    
    for (i in 1:nz) {
      xbs <- m1[i] + sqrt(v1[i]) * epsb1
      ybs <- m2[i] + sqrt(v2[i]) * epsb2
      gridb <- seq(min(c(xbs, ybs)), max(c(xbs, ybs)), length.out = min(5 * (n1 + n2), max_grid))
      fkxb <- if (k == 1) kernel.g.density(xbs, gridb, hx[i]) else kernel.e.density(xbs, gridb, hx[i])
      fkyb <- if (k == 1) kernel.g.density(ybs, gridb, hy[i]) else kernel.e.density(ybs, gridb, hy[i])
      ff_b <- pmin(fkxb, fkyb)
      OVL_ib[b, i] <- sum(ff_b) * (gridb[2] - gridb[1])
    }
    
    nulos <- nulos + as.numeric(is.na(OVL_ib[b, ]))
    print(b)
  }
  
  #BP IC
  IC1 = numeric(nz)
  IC2 = numeric(nz)
  for (i in 1:nz){
    IC1[i]=quantile(OVL_ib[,i],alpha/2,na.rm=TRUE)
    IC2[i]=quantile(OVL_ib[,i],1-alpha/2,na.rm=TRUE)
  }
  return(list(OVL=OVL,IC1=IC1,IC2=IC2,z0=z0, mu1_est= mu1_hat, mu2_est = mu2_hat, sigma1_est = var1_hat, sigma2_est = var2_hat, nulos = nulos))
}
