#' @importFrom stats coef vcov df.residual deviance pf pchisq

linear_hypothesis <- function(model, hypothesis, test = "F"){

  df = df.residual(model)
  if (test == "F" && (is.null(df) || is.na(df))){
    test = "Chisq"
  }
  if (is.null(df)){
    df = Inf
  }
  V = vcov(model)
  b = coef(model)
  if (any(is.na(b))){
    stop("there are aliased coefficients in the model")
  }

  L = matrix(0, nrow = length(hypothesis), ncol = length(b))
  colnames(L) = names(b)
  rownames(L) = hypothesis
  rhs = rep(0, length(hypothesis))
  for(i in 1:length(hypothesis)){
    parca = strsplit(gsub(" ", "", hypothesis[i]), "=", fixed = TRUE)[[1]]
    L[i, parca[1]] = 1
    if (parca[2] %in% names(b)){
      L[i, parca[2]] = -1
    } else {
      rhs[i] = as.numeric(parca[2])
    }
  }
  q = nrow(L)
  value.hyp = L %*% b - rhs
  vcov.hyp = L %*% V %*% t(L)
  SSH = as.vector(t(value.hyp) %*% solve(vcov.hyp) %*% value.hyp)
  if (!(is.finite(df) && df > 0)){
    test = "Chisq"
  }
  if (test == "F"){
    istatistik = SSH/q
    olasilik = pf(istatistik, q, df, lower.tail = FALSE)
  } else {
    istatistik = SSH
    olasilik = pchisq(SSH, q, lower.tail = FALSE)
  }

  sonuc = data.frame("Res.Df" = c(df + q, df), "Df" = c(NA, q), "stat" = c(NA, istatistik), "prob" = c(NA, olasilik), check.names = FALSE)
  names(sonuc)[3:4] = c(test, paste("Pr(>", test, ")", sep = ""))
  if (inherits(model, "lm")){
    RSS = c(deviance(model) + SSH*deviance(model)/df, deviance(model))
    sonuc = data.frame("Res.Df" = sonuc[,1], "RSS" = RSS, "Df" = sonuc[,2], "Sum of Sq" = c(NA, abs(diff(RSS))), sonuc[,3:4], check.names = FALSE)
  }
  if (!(is.finite(df) && df > 0)){
    sonuc = sonuc[,-1]
  }
  return(sonuc)
}
