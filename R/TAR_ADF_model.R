#' @importFrom stats embed lm.fit pt quantile printCoefmat

TAR_ADF_model <- function(x,m,model="TAR",th=0,include="const"){

  x = as.vector(x)
  n = length(x)
  if (any(is.na(x))){
    stop("missing values not allowed")
  }
  if ((m+1) > n){
    stop("time series too small to handle these embedding parameters")
  }
  mat = embed(x,m+1)
  yy = diff(mat[,1])
  gecikme = mat[-1,2]
  fark = diff(mat[,2:(m+1),drop=FALSE])
  if (model=="TAR"){
    z = gecikme
  } else {
    z = fark[,1]
  }
  isL = ifelse(z <= th, 1, 0)
  isH = 1 - isL
  if (min(mean(isL),mean(isH)) < 0.15 - 0.01){
    warning("\nWith the threshold you gave (", th, ") there is a regime with less than trim=15% observations (", paste(round(100*c(mean(isL),mean(isH)), 2), "%, ", sep = ""), ")\n", call. = FALSE)
  }
  if (min(mean(isL),mean(isH)) == 0){
    stop("With the threshold you gave, there is a regime with no observations!", call. = FALSE)
  }

  if (include=="const"){
    sabit = rep(1,length(yy))
    incNames = "const"
  } else if (include=="trend"){
    sabit = seq_len(length(yy))
    incNames = "trend"
  } else if (include=="both"){
    sabit = cbind(rep(1,length(yy)),seq_len(length(yy)))
    incNames = c("const","trend")
  } else {
    sabit = NULL
    incNames = NULL
  }
  xx = cbind(sabit, gecikme*isL, gecikme*(1-isL), fark)
  colnames(xx) = c(incNames, "phiL.1", "phiH.1", paste("Dphi.", 1:m))

  res = lm.fit(xx, yy)
  if (any(is.na(res$coefficients))){
    warning("Problem with the regression, it may arrive if there is only one unique value in the middle regime")
  }
  katsayi = res$coefficients
  p = length(katsayi)
  mse = sum(res$residuals^2)/n
  resvar = mse*n/(n-p)
  Qr = res$qr
  R = chol2inv(Qr$qr[1:p, 1:p, drop = FALSE])
  V = R*resvar
  V = cbind(rbind(V, 0), 0)
  katsayi = c(katsayi, th)
  names(katsayi)[p+1] = "th"

  my_list <- list("coefficients"=katsayi, "vcov"=V, "residuals"=res$residuals, "fitted.values"=res$fitted.values,
                  "k"=res$rank, "n.used"=n, "mse"=mse, "resvar"=resvar, "R"=R, "pivot"=Qr$pivot, "yy"=yy, "xx"=xx,
                  "m"=m, "model"=model, "th"=th, "include"=include, "RegProp"=c(mean(isL), mean(isH)))
  class(my_list) <- "TAR_ADF_model"
  return(my_list)
}


#' @export
#' @noRd
coef.TAR_ADF_model <- function(object, ...){
  object$coefficients
}


#' @export
#' @noRd
vcov.TAR_ADF_model <- function(object, ...){
  object$vcov
}


#' @export
#' @noRd
AIC.TAR_ADF_model <- function(object, ..., k = 2){
  object$n.used*log(object$mse) + k*object$k
}


#' @export
#' @noRd
BIC.TAR_ADF_model <- function(object, ...){
  AIC(object, k = log(object$n.used))
}


#' @export
#' @noRd
summary.TAR_ADF_model <- function(object, ...){

  n = object$n.used
  katsayi = object$coefficients[-length(object$coefficients)]
  p = length(katsayi)
  est = katsayi[object$pivot[1:p]]
  se = sqrt(diag(object$R)*object$resvar)
  tval = est/se
  tablo = cbind(est, se, tval, 2*pt(abs(tval), n - p, lower.tail = FALSE))
  dimnames(tablo) = list(names(est), c(" Estimate", " Std. Error", " t value", "Pr(>|t|)"))
  e = abs(object$residuals/object$yy)
  MAPE = mean(e[is.finite(e)])

  my_list <- list("object"=object, "coefficients"=tablo, "residuals"=object$residuals, "mse"=object$mse,
                  "AIC"=AIC(object), "MAPE"=MAPE, "th"=object$th, "RegProp"=object$RegProp, "model"=object$model, "m"=object$m)
  class(my_list) <- "summary.TAR_ADF_model"
  return(my_list)
}


#' @export
#' @noRd
print.summary.TAR_ADF_model <- function(x, digits = max(3, getOption("digits") - 2), signif.stars = getOption("show.signif.stars"), ...){

  cat("\nNon linear autoregressive model\n")
  cat("\nSETAR model ( 2 regimes)\n")
  cat("Coefficients:\n")
  print(x$object$coefficients[-length(x$object$coefficients)], ...)
  cat("\nThreshold:")
  if (x$model == "MTAR"){
    cat("\nMomentum Threshold (MTAR) Adjustment")
    D = "D"
  } else {
    D = NULL
  }
  cat("\n-Variable: Z(t) = ")
  cat("+ (1)", D, " X(t)", sep = "")
  if (x$m > 1){
    for (j in 1:(x$m - 1)){
      cat("+ (0)", D, "X(t-", j, ")", sep = "")
    }
  }
  cat("\n-Value:", format(x$th, digits = 4), "(fixed)\n")
  cat("Proportion of points in ")
  cat(paste(c("low regime:", "\t High regime:"), paste(format(100*x$RegProp, digits = 4), "%", sep = "")), "\n")
  cat("\nResiduals:\n")
  rq = structure(quantile(x$residuals, na.rm = TRUE), names = c("Min", "1Q", "Median", "3Q", "Max"))
  print(rq, digits = digits, ...)
  cat("\nFit:\n")
  cat("residuals variance = ", format(x$mse, digits = 4), ",  AIC = ", format(x$AIC, digits = 2), ", MAPE = ", format(100*x$MAPE, digits = 4), "%\n", sep = "")
  cat("\nCoefficient(s):\n\n")
  printCoefmat(x$coefficients, digits = digits, signif.stars = signif.stars, ...)
  cat("\nThreshold")
  cat("\nVariable: Z(t) = + (1) X(t) ")
  if (x$m > 1){
    for (j in 1:(x$m - 1)){
      cat("+ (0) X(t-", j, ")", sep = "")
    }
  }
  cat("\n\nValue:", format(x$th, digits = 4), "(fixed)\n")
  invisible(x)
}
