#' Confidence intervals for the covariate-specific OVL under normality
#'
#' Estimates the covariate-specific overlap coefficient (OVL) between two
#' populations under nonparametric heteroscedastic regression models with
#' normally distributed standardized errors. Confidence intervals are constructed from a normal approximation
#' on the logit scale, with the variance estimated by nonparametric bootstrap
#' resampling.
#'
#' Optionally, a common Box-Cox transformation can be estimated and applied
#' before fitting the heteroscedastic regression models.
#'
#' @param x A numeric vector containing the response or biomarker values for
#'   group 1.
#' @param y A numeric vector containing the response or biomarker values for
#'   group 2.
#' @param xz A data frame, matrix, or object coercible to a data frame
#'   containing the covariate values for group 1. The number of rows must be
#'   equal to \code{length(x)}.
#' @param yz A data frame, matrix, or object coercible to a data frame
#'   containing the covariate values for group 2. The number of rows must be
#'   equal to \code{length(y)}, and the number of columns must coincide with
#'   that of \code{xz}.
#' @param alpha A numeric value specifying the significance level used to
#'   construct the pointwise confidence intervals. The default is \code{0.05}.
#' @param B A positive integer specifying the number of bootstrap resamples.
#'   The default is \code{100}.
#' @param z0 A numeric vector, matrix, data frame, or object coercible to a
#'   data frame containing the covariate values at which the OVL and its
#'   confidence intervals are evaluated. Its number of columns must coincide
#'   with that of \code{xz} and \code{yz}. The default is
#'   \code{seq(0, 1, by = 0.2)}.
#' @param nn A numeric vector of length four containing the nearest-neighbor
#'   proportions used by \code{locfit}. Its components correspond,
#'   respectively, to the conditional mean of group 1, the conditional mean
#'   of group 2, the conditional variance of group 1, and the conditional
#'   variance of group 2. The default is
#'   \code{c(0.7, 0.7, 0.7, 0.7)}.
#' @param BC A logical value indicating whether a common Box-Cox
#'   transformation should be estimated and applied. The default is
#'   \code{FALSE}.
#' @param h_ini A numeric scalar specifying the initial value used in the
#'   numerical optimization of the Box-Cox transformation parameter. This
#'   argument is used only when \code{BC = TRUE}. The default is \code{-0.6}.
#' @param kernel A character string specifying the kernel used in the local
#'   polynomial regressions fitted with \code{locfit}. The default is
#'   \code{"epach"}, corresponding to the Epanechnikov kernel.
#' @param tol A positive numeric tolerance used to determine whether the two
#'   estimated conditional standard deviations are treated as equal. The
#'   default is \code{10^-5}.
#' @return A list containing:
#' \describe{
#'   \item{\code{OVL}}{A numeric vector containing the estimated
#'   covariate-specific OVL values.}
#'   \item{\code{IC1}}{A numeric vector containing the lower limits of the
#'   pointwise confidence intervals.}
#'   \item{\code{IC2}}{A numeric vector containing the upper limits of the
#'   pointwise confidence intervals.}
#'   \item{\code{z0}}{A data frame containing the covariate values at which
#'   the estimates were evaluated.}
#'   \item{\code{mu1_est}}{A numeric vector containing the estimated
#'   conditional means for group 1.}
#'   \item{\code{mu2_est}}{A numeric vector containing the estimated
#'   conditional means for group 2.}
#'   \item{\code{sigma1_est}}{A numeric vector containing the estimated
#'   conditional standard deviations assigned to the distribution with the
#'   smaller estimated variance.}
#'   \item{\code{sigma2_est}}{A numeric vector containing the estimated
#'   conditional standard deviations assigned to the distribution with the
#'   larger estimated variance.}
#'   \item{\code{Var_OVL_log}}{A numeric vector containing the estimated
#'   bootstrap variances of the OVL estimator on the logit scale.}
#'   \item{\code{OVL_log}}{A numeric vector containing the OVL estimates on
#'   the logit scale.}
#'   \item{\code{nulos}}{A numeric vector containing, for each covariate
#'   value, the number of bootstrap replications that produced a missing OVL
#'   estimate.}
#' }
#'
#' @importFrom locfit locfit lp
#' @importFrom stats as.formula optim pnorm predict qnorm var
#'
#' @export

OVL.AN.locfit <- function(x,y,xz,yz,alpha=0.05,B=100, z0=seq(0,1,by=0.2), nn = c(0.7,0.7,0.7,0.7) ,BC = F, h_ini=-0.6, kernel = "epach", tol = 10^-5){
  xz <- as.data.frame(xz)
  yz <- as.data.frame(yz)
  z0 <- as.data.frame(z0)
  names(xz) <- names(yz) <- names(z0) <- paste0("z", seq_len(ncol(xz)))
  lp_cov <- paste(names(xz), collapse = ", ")
  
  xo = x
  yo = y
  if(BC==TRUE){
    x_aux<-x
    y_aux<-y
    all_values<-c(x_aux,y_aux)
    if (any(all_values<=0)){
      x<-x_aux+abs(min(all_values))+(max(all_values)-min(all_values))/2
      y<-y_aux+abs(min(all_values))+(max(all_values)-min(all_values))/2
    } else {
      x<-x_aux
      y<-y_aux
    }
    xo=x
    yo=y
    hhat=optim(h_ini,likbox, x=xo, y=yo, xz=xz, yz=yz, method="L-BFGS-B",lower=-2,upper=2)$par
    if (abs(hhat)<1e-5){
      x=log(xo)
      y=log(yo)
    }else{
      x=((xo^hhat)-1)/hhat
      y=((yo^hhat)-1)/hhat
    }
  }else{
    x=xo
    y=yo
  }
  
  form_mu1 <- as.formula(paste0("x ~ lp(", lp_cov, ", deg = 1, nn = ", nn[1], ")"))
  form_mu2 <- as.formula(paste0("y ~ lp(", lp_cov, ", deg = 1, nn = ", nn[2], ")"))
  
  fit_mu1 <- locfit(form_mu1, data = data.frame(x = x, xz), kern = kernel)
  fit_mu2 <- locfit(form_mu2, data = data.frame(y = y, yz), kern = kernel)
  
  mu1_hat <- predict(fit_mu1, newdata = z0)
  mu2_hat <- predict(fit_mu2, newdata = z0)
  
  resid1_sq <- (x - predict(fit_mu1, newdata = xz))^2
  resid2_sq <- (y - predict(fit_mu2, newdata = yz))^2
  
  form_var1 <- as.formula(paste0("resid1_sq ~ lp(", lp_cov, ", deg = 1, nn = ", nn[3], ")"))
  
  form_var2 <- as.formula(paste0("resid2_sq ~ lp(", lp_cov, ", deg = 1, nn = ", nn[4], ")"))
  
  fit_var1 <- locfit(form_var1, data = data.frame(resid1_sq = resid1_sq, xz), kern = kernel)
  
  fit_var2 <- locfit(form_var2, data = data.frame(resid2_sq = resid2_sq, yz), kern = kernel)
  
  sigma1_hat <- sqrt(pmax(predict(fit_var1, newdata = z0), 1e-5))
  
  sigma2_hat <- sqrt(pmax(predict(fit_var2, newdata = z0), 1e-5))
  
  IC1 <- numeric(nrow(z0))
  IC2 <- numeric(nrow(z0))
  
  idx <- which(sigma2_hat < sigma1_hat)
  if(length(idx) > 0){
    tmp_mu <- mu1_hat[idx]
    tmp_sig <- sigma1_hat[idx]
    mu1_hat[idx] <- mu2_hat[idx]
    sigma1_hat[idx] <- sigma2_hat[idx]
    mu2_hat[idx] <- tmp_mu
    sigma2_hat[idx] <- tmp_sig
  }
  
  idx_equal <- which(abs(sigma1_hat - sigma2_hat) < tol)
  idx_diff  <- which(abs(sigma1_hat - sigma2_hat) >= tol)
  ovl_hat <- rep(NA_real_, nrow(z0))
  
  if(length(idx_equal)>0){
    sigma <- pmax(sigma1_hat[idx_equal], sigma2_hat[idx_equal])
    ovl_hat[idx_equal] <- 2 * pnorm(-abs(mu1_hat[idx_equal] - mu2_hat[idx_equal]) / (2 * sigma))
    print("Caso especial")
  }
  
  if(length(idx_diff)>0){
    x1=((mu1_hat[idx_diff]*sigma2_hat[idx_diff]^2-mu2_hat[idx_diff]*sigma1_hat[idx_diff]^2)-sigma1_hat[idx_diff]*sigma2_hat[idx_diff]*sqrt((mu1_hat[idx_diff]-mu2_hat[idx_diff])^2+(sigma1_hat[idx_diff]^2-sigma2_hat[idx_diff]^2)*log(sigma1_hat[idx_diff]^2/sigma2_hat[idx_diff]^2)))/(sigma2_hat[idx_diff]^2-sigma1_hat[idx_diff]^2)
    x2=((mu1_hat[idx_diff]*sigma2_hat[idx_diff]^2-mu2_hat[idx_diff]*sigma1_hat[idx_diff]^2)+sigma1_hat[idx_diff]*sigma2_hat[idx_diff]*sqrt((mu1_hat[idx_diff]-mu2_hat[idx_diff])^2+(sigma1_hat[idx_diff]^2-sigma2_hat[idx_diff]^2)*log(sigma1_hat[idx_diff]^2/sigma2_hat[idx_diff]^2)))/(sigma2_hat[idx_diff]^2-sigma1_hat[idx_diff]^2)
    ovl_hat[idx_diff]=1+pnorm((x1-mu1_hat[idx_diff])/sigma1_hat[idx_diff])-pnorm((x1-mu2_hat[idx_diff])/sigma2_hat[idx_diff])-pnorm((x2-mu1_hat[idx_diff])/sigma1_hat[idx_diff])+pnorm((x2-mu2_hat[idx_diff])/sigma2_hat[idx_diff])
    print("Caso paper")
  }
  
  OVL_ib <- matrix(NA, nrow = B, ncol = nrow(z0))
  nulos <- numeric(nrow(z0))
  for(b in 1:B){
    ind_x <- sample(1:length(x), replace = TRUE)
    ind_y <- sample(1:length(y), replace = TRUE)
    
    xb <- xo[ind_x]
    yb <- yo[ind_y]
    xzb <- xz[ind_x, , drop = FALSE]
    yzb <- yz[ind_y, , drop = FALSE]
    
    if(BC==TRUE){
      hhat=optim(h_ini,likbox, x = xb, y = yb, xz = xzb, yz = yzb ,method="L-BFGS-B",lower=-2,upper=2)$par
      if (abs(hhat)<1e-5){
        x=log(xb)
        y=log(yb)
      }else{
        x=((xb^hhat)-1)/hhat
        y=((yb^hhat)-1)/hhat
      }
    }else{
      x=xb
      y=yb
    }
    
    fit_b_mu1 <- locfit(form_mu1,data = data.frame(x = x, xzb),kern = kernel)
    fit_b_mu2 <- locfit(form_mu2,data = data.frame(y = y, yzb),kern = kernel)
    
    mu1b <- predict(fit_b_mu1, newdata = z0)
    mu2b <- predict(fit_b_mu2, newdata = z0)
    
    res1b_sq <- (x - predict(fit_b_mu1, newdata = xzb))^2
    res2b_sq <- (y - predict(fit_b_mu2, newdata = yzb))^2
    
    fit_b_var1 <- locfit(form_var1,data = data.frame(resid1_sq = res1b_sq, xzb),kern = kernel)
    
    fit_b_var2 <- locfit(form_var2,data = data.frame(resid2_sq = res2b_sq, yzb),kern = kernel)
    
    var1b <- sqrt(pmax(predict(fit_b_var1, newdata = z0), 1e-5))
    
    var2b <- sqrt(pmax(predict(fit_b_var2, newdata = z0), 1e-5))
    
    idxb <- which(var2b < var1b)
    if(length(idxb) > 0){
      tmp_mu <- mu1b[idxb]
      tmp_sig <- var1b[idxb]
      mu1b[idxb] <- mu2b[idxb]
      var1b[idxb] <- var2b[idxb]
      mu2b[idxb] <- tmp_mu
      var2b[idxb] <- tmp_sig
    }
    
    idx_equal <- which(abs(var1b - var2b) < tol)
    idx_diff <- which(abs(var1b - var2b) >= tol)
    OVL_b <- rep(NA_real_, nrow(z0))
    
    if(length(idx_equal)>0){
      sigma <- pmax(var1b[idx_equal], var2b[idx_equal])
      OVL_b[idx_equal] <- 2 * pnorm(-abs(mu1b[idx_equal] - mu2b[idx_equal]) / (2 * sigma))
    }
    
    if(length(idx_diff)>0){
      x1b <- ((mu1b[idx_diff] * var2b[idx_diff]^2 - mu2b[idx_diff] * var1b[idx_diff]^2) - var1b[idx_diff] * var2b[idx_diff] * sqrt((mu1b[idx_diff] - mu2b[idx_diff])^2 + (var1b[idx_diff]^2 - var2b[idx_diff]^2) * log(var1b[idx_diff]^2 / var2b[idx_diff]^2))) /(var2b[idx_diff]^2 - var1b[idx_diff]^2)
      
      x2b <- ((mu1b[idx_diff] * var2b[idx_diff]^2 - mu2b[idx_diff] * var1b[idx_diff]^2) + var1b[idx_diff] * var2b[idx_diff] * sqrt((mu1b[idx_diff] - mu2b[idx_diff])^2 + (var1b[idx_diff]^2 - var2b[idx_diff]^2) * log(var1b[idx_diff]^2 / var2b[idx_diff]^2))) /(var2b[idx_diff]^2 - var1b[idx_diff]^2)
      
      OVL_b[idx_diff] <- 1 + pnorm((x1b - mu1b[idx_diff]) / var1b[idx_diff]) - pnorm((x1b - mu2b[idx_diff]) / var2b[idx_diff]) - pnorm((x2b - mu1b[idx_diff]) / var1b[idx_diff]) + pnorm((x2b - mu2b[idx_diff]) / var2b[idx_diff])
    }
    OVL_ib[b, ] <- OVL_b
    nulos <- nulos + as.numeric(is.na(OVL_ib[b, ]))
    
  }
  ovl_corr <- ovl_hat
  
  var_OVL = apply(OVL_ib, 2, var, na.rm = T)
  var_OVL_log=var_OVL/(ovl_corr*(1-ovl_corr))^2
  OVL_log=log(ovl_corr/(1-ovl_corr))
  IC1o=OVL_log-qnorm(1-alpha/2)*sqrt(var_OVL_log)
  IC2o=OVL_log+qnorm(1-alpha/2)*sqrt(var_OVL_log)
  IC1=exp(IC1o)/(1+exp(IC1o))
  IC2=exp(IC2o)/(1+exp(IC2o))
  return(list(OVL=ovl_hat,IC1=IC1,IC2=IC2,z0=z0, mu1_est= mu1_hat, mu2_est = mu2_hat, sigma1_est = sigma1_hat, sigma2_est = sigma2_hat, Var_OVL_log = var_OVL_log, OVL_log = OVL_log, nulos = nulos ))
}
