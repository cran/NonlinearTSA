#' @importFrom stats nls.control numericDeriv

nls_LM <- function(formula, start, control = nls.control()){

  data = parent.frame()
  env = environment(formula)
  pnames = names(start)
  varNames = all.vars(formula)
  varNames = varNames[is.na(match(varNames, pnames))]
  mf = list()
  for (var in varNames){
    mf[[var]] = eval(as.name(var), data, env)
  }
  mf = c(mf, start)
  lhs = eval(formula[[2L]], envir = mf)
  m = match(names(start), names(mf))
  FCT = function(par){
    mf[m] = par
    rhs = eval(formula[[3L]], envir = mf, environment(formula))
    lhs - rhs
  }
  maxiter = control$maxiter
  if (maxiter > 1024){
    maxiter = 1024
    warning("resetting `maxiter' to 1024!")
  }
  sonuc = lmdif(FCT, unlist(start), ftol = sqrt(.Machine$double.eps), xtol = sqrt(.Machine$double.eps), gtol = 0,
                maxfev = 100*(length(start) + 1), epsfcn = 0, factor = 100, maxiter = maxiter)
  par = sonuc$par
  names(par) = pnames

  env2 = new.env(hash = TRUE, parent = environment(formula))
  for (i in varNames){
    env2[[i]] = mf[[i]]
  }
  for (i in pnames){
    env2[[i]] = as.double(par[[i]])
  }
  gr = attr(numericDeriv(formula[[3L]], pnames, env2), "gradient")
  QR = qr(gr)
  if (QR$rank < min(dim(QR$qr))){
    stop("singular gradient matrix at initial parameter estimates")
  }

  my_list <- list("coefficients"=par, "residuals"=as.vector(FCT(par)), "info"=sonuc$info, "niter"=sonuc$niter)
  return(my_list)
}


lmdif <- function(fcn, x, ftol, xtol, gtol, maxfev, epsfcn, factor, maxiter){

  epsmch = 2.22044604926e-16
  p1 = 0.1
  p5 = 0.5
  p25 = 0.25
  p75 = 0.75
  p0001 = 0.0001
  n = length(x)
  info = 0
  nfev = 0
  niter = 0
  fvec = as.double(fcn(x))
  if (!is.numeric(fvec) || length(fvec) == 0){
    stop("evaluation of fn function returns non-sensible value!")
  }
  m = length(fvec)
  nfev = 1
  fnorm = enorm(fvec)
  par = 0
  iter = 1
  diag = numeric(n)
  xnorm = 0
  delta = 0
  bitti = FALSE

  repeat{
    fjac = fdjac2(fcn, x, fvec, epsfcn)
    nfev = nfev + n
    niter = niter + 1
    if (niter == maxiter){
      info = -1
      break
    }
    ayris = qrfac(m, n, fjac)
    fjac = ayris$a
    ipvt = ayris$ipvt
    wa1 = ayris$rdiag
    wa2 = ayris$acnorm
    if (iter == 1){
      diag = wa2
      diag[wa2 == 0] = 1
      wa3 = diag*x
      xnorm = enorm(wa3)
      delta = factor*xnorm
      if (delta == 0){
        delta = factor
      }
    }
    wa4 = fvec
    qtf = numeric(n)
    for (j in 1:n){
      if (fjac[j,j] != 0){
        toplam = 0
        for (i in j:m){
          toplam = toplam + fjac[i,j]*wa4[i]
        }
        temp = -toplam/fjac[j,j]
        wa4[j:m] = wa4[j:m] + fjac[j:m,j]*temp
      }
      fjac[j,j] = wa1[j]
      qtf[j] = wa4[j]
    }
    gnorm = 0
    if (fnorm != 0){
      for (j in 1:n){
        l = ipvt[j]
        if (wa2[l] != 0){
          toplam = 0
          for (i in 1:j){
            toplam = toplam + fjac[i,j]*(qtf[i]/fnorm)
          }
          gnorm = max(gnorm, abs(toplam/wa2[l]))
        }
      }
    }
    if (gnorm <= gtol){
      info = 4
    }
    if (info != 0){
      break
    }
    diag = pmax(diag, wa2)

    repeat{
      lmp = lmpar(n, fjac, ipvt, diag, qtf, delta, par)
      par = lmp$par
      wa1 = -lmp$x
      wa2 = x + wa1
      wa3 = diag*wa1
      pnorm = enorm(wa3)
      if (iter == 1){
        delta = min(delta, pnorm)
      }
      wa4 = as.double(fcn(wa2))
      nfev = nfev + 1
      fnorm1 = enorm(wa4)
      actred = -1
      if (p1*fnorm1 < fnorm){
        actred = 1 - (fnorm1/fnorm)^2
      }
      wa3 = numeric(n)
      for (j in 1:n){
        l = ipvt[j]
        temp = wa1[l]
        wa3[1:j] = wa3[1:j] + fjac[1:j,j]*temp
      }
      temp1 = enorm(wa3)/fnorm
      temp2 = (sqrt(par)*pnorm)/fnorm
      prered = temp1^2 + temp2^2/p5
      dirder = -(temp1^2 + temp2^2)
      ratio = 0
      if (prered != 0){
        ratio = actred/prered
      }
      if (ratio <= p25){
        if (actred >= 0){
          temp = p5
        }
        if (actred < 0){
          temp = p5*dirder/(dirder + p5*actred)
        }
        if (p1*fnorm1 >= fnorm || temp < p1){
          temp = p1
        }
        delta = temp*min(delta, pnorm/p1)
        par = par/temp
      } else {
        if (!(par != 0 && ratio < p75)){
          delta = pnorm/p5
          par = p5*par
        }
      }
      if (ratio >= p0001){
        x = wa2
        wa2 = diag*x
        fvec = wa4
        xnorm = enorm(wa2)
        fnorm = fnorm1
        iter = iter + 1
      }
      if (abs(actred) <= ftol && prered <= ftol && p5*ratio <= 1){
        info = 1
      }
      if (delta <= xtol*xnorm){
        info = 2
      }
      if (abs(actred) <= ftol && prered <= ftol && p5*ratio <= 1 && info == 2){
        info = 3
      }
      if (info != 0){
        bitti = TRUE
        break
      }
      if (nfev >= maxfev){
        info = 5
      }
      if (abs(actred) <= epsmch && prered <= epsmch && p5*ratio <= 1){
        info = 6
      }
      if (delta <= epsmch*xnorm){
        info = 7
      }
      if (gnorm <= epsmch){
        info = 8
      }
      if (info != 0){
        bitti = TRUE
        break
      }
      if (ratio >= p0001){
        break
      }
    }
    if (bitti){
      break
    }
  }

  my_list <- list("par"=x, "fvec"=fvec, "info"=info, "nfev"=nfev, "niter"=niter)
  return(my_list)
}


fdjac2 <- function(fcn, x, fvec, epsfcn){

  epsmch = 2.22044604926e-16
  eps = sqrt(max(epsfcn, epsmch))
  n = length(x)
  m = length(fvec)
  fjac = matrix(0, nrow = m, ncol = n)
  for (j in 1:n){
    temp = x[j]
    h = eps*abs(temp)
    if (h == 0){
      h = eps
    }
    x[j] = temp + h
    wa = as.double(fcn(x))
    x[j] = temp
    fjac[,j] = (wa - fvec)/h
  }
  return(fjac)
}


enorm <- function(x){

  rdwarf = 3.834e-20
  rgiant = 1.304e19
  s1 = 0
  s2 = 0
  s3 = 0
  x1max = 0
  x3max = 0
  n = length(x)
  if (n == 0){
    return(0)
  }
  agiant = rgiant/n
  for (i in 1:n){
    xabs = abs(x[i])
    if (xabs > rdwarf && xabs < agiant){
      s2 = s2 + xabs^2
    } else if (xabs <= rdwarf){
      if (xabs > x3max){
        s3 = 1 + s3*(x3max/xabs)^2
        x3max = xabs
      } else if (xabs != 0){
        s3 = s3 + (xabs/x3max)^2
      }
    } else {
      if (xabs > x1max){
        s1 = 1 + s1*(x1max/xabs)^2
        x1max = xabs
      } else {
        s1 = s1 + (xabs/x1max)^2
      }
    }
  }
  if (s1 != 0){
    return(x1max*sqrt(s1 + (s2/x1max)/x1max))
  }
  if (s2 != 0){
    if (s2 >= x3max){
      return(sqrt(s2*(1 + (x3max/s2)*(x3max*s3))))
    } else {
      return(sqrt(x3max*((s2/x3max) + (x3max*s3))))
    }
  }
  return(x3max*sqrt(s3))
}


qrfac <- function(m, n, a){

  epsmch = 2.22044604926e-16
  p05 = 0.05
  acnorm = numeric(n)
  rdiag = numeric(n)
  wa = numeric(n)
  ipvt = 1:n
  for (j in 1:n){
    acnorm[j] = enorm(a[,j])
    rdiag[j] = acnorm[j]
    wa[j] = rdiag[j]
  }
  minmn = min(m, n)
  for (j in 1:minmn){
    kmax = j
    for (k in j:n){
      if (rdiag[k] > rdiag[kmax]){
        kmax = k
      }
    }
    if (kmax != j){
      temp = a[,j]
      a[,j] = a[,kmax]
      a[,kmax] = temp
      rdiag[kmax] = rdiag[j]
      wa[kmax] = wa[j]
      k = ipvt[j]
      ipvt[j] = ipvt[kmax]
      ipvt[kmax] = k
    }
    ajnorm = enorm(a[j:m,j])
    if (ajnorm != 0){
      if (a[j,j] < 0){
        ajnorm = -ajnorm
      }
      a[j:m,j] = a[j:m,j]/ajnorm
      a[j,j] = a[j,j] + 1
      jp1 = j + 1
      if (n >= jp1){
        for (k in jp1:n){
          toplam = 0
          for (i in j:m){
            toplam = toplam + a[i,j]*a[i,k]
          }
          temp = toplam/a[j,j]
          a[j:m,k] = a[j:m,k] - temp*a[j:m,j]
          if (rdiag[k] != 0){
            temp = a[j,k]/rdiag[k]
            rdiag[k] = rdiag[k]*sqrt(max(0, 1 - temp^2))
            if (p05*(rdiag[k]/wa[k])^2 <= epsmch){
              rdiag[k] = enorm(a[jp1:m,k])
              wa[k] = rdiag[k]
            }
          }
        }
      }
    }
    rdiag[j] = -ajnorm
  }

  my_list <- list("a"=a, "ipvt"=ipvt, "rdiag"=rdiag, "acnorm"=acnorm)
  return(my_list)
}


lmpar <- function(n, r, ipvt, diag, qtb, delta, par){

  dwarf = 2.22507385852e-308
  p1 = 0.1
  p001 = 0.001
  nsing = n
  wa1 = numeric(n)
  for (j in 1:n){
    wa1[j] = qtb[j]
    if (r[j,j] == 0 && nsing == n){
      nsing = j - 1
    }
    if (nsing < n){
      wa1[j] = 0
    }
  }
  if (nsing >= 1){
    for (k in 1:nsing){
      j = nsing - k + 1
      wa1[j] = wa1[j]/r[j,j]
      temp = wa1[j]
      jm1 = j - 1
      if (jm1 >= 1){
        wa1[1:jm1] = wa1[1:jm1] - r[1:jm1,j]*temp
      }
    }
  }
  x = numeric(n)
  for (j in 1:n){
    l = ipvt[j]
    x[l] = wa1[j]
  }
  iter = 0
  wa2 = diag*x
  dxnorm = enorm(wa2)
  fp = dxnorm - delta
  if (fp <= p1*delta){
    my_list <- list("par"=0, "x"=x)
    return(my_list)
  }
  parl = 0
  if (nsing >= n){
    for (j in 1:n){
      l = ipvt[j]
      wa1[j] = diag[l]*(wa2[l]/dxnorm)
    }
    for (j in 1:n){
      toplam = 0
      jm1 = j - 1
      if (jm1 >= 1){
        for (i in 1:jm1){
          toplam = toplam + r[i,j]*wa1[i]
        }
      }
      wa1[j] = (wa1[j] - toplam)/r[j,j]
    }
    temp = enorm(wa1)
    parl = ((fp/delta)/temp)/temp
  }
  for (j in 1:n){
    toplam = 0
    for (i in 1:j){
      toplam = toplam + r[i,j]*qtb[i]
    }
    l = ipvt[j]
    wa1[j] = toplam/diag[l]
  }
  gnorm = enorm(wa1)
  paru = gnorm/delta
  if (paru == 0){
    paru = dwarf/min(delta, p1)
  }
  par = max(par, parl)
  par = min(par, paru)
  if (par == 0){
    par = gnorm/dxnorm
  }

  repeat{
    iter = iter + 1
    if (par == 0){
      par = max(dwarf, p001*paru)
    }
    temp = sqrt(par)
    wa1 = temp*diag
    coz = qrsolv(n, r, ipvt, wa1, qtb)
    r = coz$r
    x = coz$x
    sdiag = coz$sdiag
    wa2 = diag*x
    dxnorm = enorm(wa2)
    temp = fp
    fp = dxnorm - delta
    if (abs(fp) <= p1*delta || (parl == 0 && fp <= temp && temp < 0) || iter == 10){
      break
    }
    for (j in 1:n){
      l = ipvt[j]
      wa1[j] = diag[l]*(wa2[l]/dxnorm)
    }
    for (j in 1:n){
      wa1[j] = wa1[j]/sdiag[j]
      temp = wa1[j]
      jp1 = j + 1
      if (n >= jp1){
        wa1[jp1:n] = wa1[jp1:n] - r[jp1:n,j]*temp
      }
    }
    temp = enorm(wa1)
    parc = ((fp/delta)/temp)/temp
    if (fp > 0){
      parl = max(parl, par)
    }
    if (fp < 0){
      paru = min(paru, par)
    }
    par = max(parl, par + parc)
  }

  my_list <- list("par"=par, "x"=x)
  return(my_list)
}


qrsolv <- function(n, r, ipvt, diag, qtb){

  p5 = 0.5
  p25 = 0.25
  x = numeric(n)
  wa = numeric(n)
  sdiag = numeric(n)
  for (j in 1:n){
    r[j:n,j] = r[j,j:n]
    x[j] = r[j,j]
    wa[j] = qtb[j]
  }
  for (j in 1:n){
    l = ipvt[j]
    if (diag[l] != 0){
      sdiag[j:n] = 0
      sdiag[j] = diag[l]
      qtbpj = 0
      for (k in j:n){
        if (sdiag[k] != 0){
          if (abs(r[k,k]) >= abs(sdiag[k])){
            tn = sdiag[k]/r[k,k]
            cs = p5/sqrt(p25 + p25*tn^2)
            sn = cs*tn
          } else {
            cotan = r[k,k]/sdiag[k]
            sn = p5/sqrt(p25 + p25*cotan^2)
            cs = sn*cotan
          }
          r[k,k] = cs*r[k,k] + sn*sdiag[k]
          temp = cs*wa[k] + sn*qtbpj
          qtbpj = -sn*wa[k] + cs*qtbpj
          wa[k] = temp
          kp1 = k + 1
          if (n >= kp1){
            temp = cs*r[kp1:n,k] + sn*sdiag[kp1:n]
            sdiag[kp1:n] = -sn*r[kp1:n,k] + cs*sdiag[kp1:n]
            r[kp1:n,k] = temp
          }
        }
      }
    }
    sdiag[j] = r[j,j]
    r[j,j] = x[j]
  }
  nsing = n
  for (j in 1:n){
    if (sdiag[j] == 0 && nsing == n){
      nsing = j - 1
    }
    if (nsing < n){
      wa[j] = 0
    }
  }
  if (nsing >= 1){
    for (k in 1:nsing){
      j = nsing - k + 1
      toplam = 0
      jp1 = j + 1
      if (nsing >= jp1){
        for (i in jp1:nsing){
          toplam = toplam + r[i,j]*wa[i]
        }
      }
      wa[j] = (wa[j] - toplam)/sdiag[j]
    }
  }
  for (j in 1:n){
    l = ipvt[j]
    x[l] = wa[j]
  }

  my_list <- list("r"=r, "x"=x, "sdiag"=sdiag)
  return(my_list)
}
