#load relevant packages
pack=c('MASS','rsem','mvtnorm','lavaan','parallel')
lapply(pack, require, character.only=T)

## Note from Brenna: about changes to p = 15
# 1, p/3 + 1, 2*p/3 + 1 corresponds to first loadings (1, 4, 7) in p = 9
# p + 1, p + 4, p + 6 corresponds to factor correlations (10, 13, 15) in p = 9
## ================================================================
## Jan.9th, 2017, by Ge Jiang
## Program used to:
## 1) generate data under H0 and Ha (Zhang and Yuan, 2016)
## 2) Compute standard F_ml and robust F_ml (M-estimates)
## 3) Compute delta, delta_D_hat (& CI), delta_D_tilda, tau_D_hat (Yuan, 2004)
## X) Define separation between H0 and Ha using CV (Deprecated)
## 4) Compute the three newly proposed effect sizes
## ================================================================
## Feb.20th, 2017, revisions:
## 1) Fun 1.3: Multivariate t-distribution (Brenna)
## 2) Fun 1.3-1.5:Generate nonnormal data
## 3) Fun 1.6: Elliptical distribution
## ================================================================
## May.3rd, 2017:
## 1) Fun 1.8: Multivariate uniform distribution (skew/kurt < normal)
## 2) Fun 4.1: Compute Fml0 and Percent with do.one1;
## 3) Fun 4.1: Move submisson function do.one1 to the current R file;
## ================================================================
## May.16th, 2017:
## 1) Fun 4.1: Add ES2_3=max(0,ES2) to reduce positive bias;
## 2) Fun 4.1: change a few notations: 'ncp' to 'fmlo', 'fmlo' to 'fmlo_hat' according to http://dx.doi.org/10.1080/10705511.2015.1118692
## 3) Fun 4.1: when T_mlo<df is negative, 'fmlo_hat' is computed as -sqrt(abs((T_mlo-df)/(n-1)));
## 4) Fun 4.1: when E(T|H1)-E(T|H0) is negative, 'ES3' is computed as -ES3 to reflect the negative sign;
## ================================================================
## May.21st, 2017:
## 1) Fun 4.1: Add dozens of new effect size measures and standardized statistics according to Ke-Hai's email notes, see the comments under do.one1();

## ==============================================================
## 1.1 Generate Population CovMat (equal p for each m)
## This function applies to model structure with equal p for each m;
## e.g. 9 variables with 3 loaded on each factor
## p: #variables; m: #factors; abc: added dashed line;
## true.theta: first p elements are factor loadings + factor var/covariances + error variances
## ==============================================================
gen.popcov = function(true.theta, p, m, abc=0){
  group = split(1:p,rep(1:m,each=p/m)) # factor membership label

  ##factor loadings
  Lambda = matrix(0, p, m)
  for (j in 1 : m){
    Lambda[group[[j]], j] = true.theta[group[[j]]]
  }
  #this line is to add extra loadings
  Lambda[cbind((1:m)*p/m, c(2:m,1))] = abc

  ##factor correlations
  Phi = diag(1, m)
  Phi[lower.tri(Phi, diag=T)] = true.theta[(p+1):(p+m*(m+1)/2)] #column-wise
  Phi = Phi + t(Phi) - diag(diag(Phi), m)

  ##error variances
  Psi = diag(tail(true.theta, p), p)

  ##True poulation covariance matrix
  Sigma0 = Lambda%*%Phi%*%t(Lambda) + Psi

  return(Sigma0=Sigma0)
}

## ==============================================================
## 1.2 Generate data with nrep replications
## ==============================================================
gen.data = function(Sigma0, n, p, nrep, seed=0){
  set.seed(seed) #set seeds so the results are replicable
  seed.bank = sample(1:1E+6, nrep)
  dat = list()
  for (i in 1:nrep){
    set.seed(seed.bank[i])
    dat[[i]] = rmvnorm(n, mean = rep(0, p), sigma = Sigma0)
  }
  return(dat)
}

## ==============================================================
## 1.3 Generate data with t-distribution (heavy-tailed)
## ==============================================================
gen.tdata = function(Sigma0, n, p, df=5, nrep, seed = 10){
  set.seed(seed) #set seeds so the results are replicable
  seed.bank = sample(1:1E+6, nrep)
  dat = list()
  for (i in 1:nrep){
    set.seed(seed.bank[i])
    dat[[i]] = rmvt(n = n, sigma = Sigma0, df = df)
  }
  return(dat)
}

## ==============================================================
## 1.4 Generate data from the exponential distribution (skewed)
## ==============================================================
gen.exp.data = function(Sigma0, n, p, nrep, seed=20){
  set.seed(seed) #set seeds so the results are replicable
  seed.bank = sample(1:1E+6, nrep)
  Sig12 = (eigen(Sigma0)$vector) %*% diag(sqrt(eigen(Sigma0)$values)) %*% t(eigen(Sigma0)$vector)
  dat = list()
  for (i in 1:nrep){
    set.seed(seed.bank[i])
    z = matrix(rexp(n*p, rate=1) - 1, n, byrow = T) #standard exponential
    dat[[i]] = z%*%Sig12
  }
  return(dat)
}

## ==============================================================
## 1.5 Generate data a mixture normal distribution (Contaminated with outliers)
## ==============================================================
# outliers have different mean
gen.mix.data1 = function(Sigma0, n, p, nrep, seed=30, a=0.05){
  set.seed(seed) #set seeds so the results are replicable
  seed.bank = sample(1:1E+6, nrep)
  dat = list()
  for (i in 1:nrep){
    set.seed(seed.bank[i])
    z1 = rmvnorm(n, mean = rep(0, p), sigma = Sigma0)
    ind = sample(1:n, round(a*n))
    z1[ind, ] = rmvnorm(length(ind), mean = rep(10, p), sigma = Sigma0)
    dat[[i]] = z1
  }
  return(dat)
}

# outliers have different variance
gen.mix.data2 = function(Sigma0, n, p, nrep, seed=40, a=0.05){
  set.seed(seed) #set seeds so the results are replicable
  seed.bank = sample(1:1E+6, nrep)
  dat = list()
  for (i in 1:nrep){
    set.seed(seed.bank[i])
    z1 = rmvnorm(n, mean = rep(0, p), sigma = Sigma0)
    ind = sample(1:n, round(a*n))
    z1[ind, ] = rmvnorm(length(ind), mean = rep(0, p), sigma = 3*Sigma0)
    dat[[i]] = z1
  }
  return(dat)
}

# outliers have different mean and variance
gen.mix.data3 = function(Sigma0, n, p, nrep, seed=50, a=0.05){
  set.seed(seed) #set seeds so the results are replicable
  seed.bank = sample(1:1E+6, nrep)
  dat = list()
  for (i in 1:nrep){
    set.seed(seed.bank[i])
    z1 = rmvnorm(n, mean = rep(0, p), sigma = Sigma0)
    ind = sample(1:n, round(a*n))
    z1[ind, ] = rmvnorm(length(ind), mean = rep(10, p), sigma = 3*Sigma0)
    dat[[i]] = z1
  }
  return(dat)
}
## ==============================================================
## 1.6 Elliptical distribution
## ==============================================================
gen.elip.data = function(Sigma0, n, p, nrep, seed=60){
  #cat('Generating elliptical Data', '\n')
  set.seed(seed) #set seeds so the results are replicable
  seed.bank = sample(1:1E+6, nrep)
  dat = list()
  for (i in 1:nrep){
    set.seed(seed.bank[i])
    x = rmvnorm(n, mean = rep(0, p), sigma = Sigma0)
    chis5 <- 2*rgamma(n=n,shape=2.5,scale=1)
    scal2 <- sqrt(chis5/3.0)                 #1/r
    scal2_mat <- matrix(rep(scal2,p),ncol=p)
    dat[[i]] <- x/scal2_mat  #elliptically distributed x;
  }
  return(dat)
}

## ==============================================================
## 1.7 Nonnormal data by scaling exponentional distribution
## ==============================================================
gen.nonormal1 = function(Sigma0, n, p, nrep, seed=70){
  set.seed(seed) #set seeds so the results are replicable
  seed.bank = sample(1:1E+6, nrep)
  Sig12 = (eigen(Sigma0)$vector) %*% diag(sqrt(eigen(Sigma0)$values)) %*% t(eigen(Sigma0)$vector)
  dat = list()
  for (i in 1:nrep){
    set.seed(seed.bank[i])
    z = matrix(rexp(n*p, rate=1) - 1, n, byrow = T) #standard exponential
    chis5 <- 2*rgamma(n=n,shape=2.5,scale=1)
    scal2 <- sqrt(chis5/3.0)                 #1/r
    scal2_mat <- matrix(rep(scal2,p),ncol=p)
    dat[[i]] <- z%*%Sig12/scal2_mat  #elliptically distributed x;
  }
  return(dat)
}

## ==============================================================
## 1.8 Generate data from standard uniform distribution
## ==============================================================
gen.uniform = function(Sigma0, n, p, nrep, seed=80){
  set.seed(seed) #set seeds so the results are replicable
  seed.bank = sample(1:1E+6, nrep)
  Sig12 = (eigen(Sigma0)$vector) %*% diag(sqrt(eigen(Sigma0)$values)) %*% t(eigen(Sigma0)$vector)
  dat = list()
  for (i in 1:nrep){
    set.seed(seed.bank[i])
    z = matrix((runif(n*p) - 0.5)*sqrt(12), n, byrow = T) #standard uniform
    dat[[i]] = z%*%Sig12
  }
  return(dat)
}



## ==============================================================
## 2.1 Get starting values from S
## ==============================================================
initial = function(S, m, fix.first.loadings = T){
  p = ncol(S)
  rho = matrix(0.5, m, m); diag(rho) = 1
  theta0 = c(sqrt(0.5*diag(S)), rho[lower.tri(rho, diag=T)], 0.5*diag(S)) # uses the sample variance to get starting values
  if (fix.first.loadings){
    diag(rho) = 0.5*diag(S)[seq(1,p,by=p/m)] # factor variances set free
    theta0 = c(sqrt(0.5*diag(S)), rho[lower.tri(rho, diag=T)], 0.5*diag(S))
    theta0[ seq(1,p,by=p/m) ] = 1 # fixes first loadings to 1
  }
  return(theta0)
}

## ===============================================
## 2.2 Gamma matrix used in (Yuan, 2004, equ 2.10)
## ===============================================
get.gamma = function(data){
  ###gamma matrix
  p = ncol(data)
  n = nrow(data)
  pstar = p*(p+1)/2
  xc = scale(data, scale = F)  ##centralized
  ymatr = matrix(NA, n, pstar)
  for (i in 1 : n){
    ymatr[i,] = lav_matrix_vech(crossprod(t(xc[i,])))
  }
  gamma = cov(ymatr)*(n-1)/n
  return(gamma)
}

## =================================================
## 2.3 Derivative of lav_matrix_vech(Sigma), namely, sigma_dot
## =================================================
sigdsig = function(theta0, p=15, m=3){
  group = split(1:p,rep(1:m,each=p/m)) # factor membership label

  ##factor loadings
  Lambda = matrix(0, p, m)
  for (j in 1 : m){
    Lambda[group[[j]], j] = theta0[group[[j]]]
  }

  ##factor correlations
  Phi = diag(1, m)
  Phi[lower.tri(Phi, diag=T)] = theta0[(p+1):(p+m*(m+1)/2)]  #column-wise
  Phi = Phi + t(Phi) - diag(diag(Phi), m)

  ##error variances
  Psi = diag(tail(theta0, p), p)

  ##True poulation covariance matrix
  Sigma0 = Lambda%*%Phi%*%t(Lambda) + Psi

  vsig0 = lav_matrix_vech(Sigma0)
  lph = Lambda%*%Phi
  phl = Phi%*%t(Lambda)

  dsigma = array(0, dim = c(p, p, length(theta0))) #1st-order derivative of Sigma
  d.vechS = matrix(0, length(vsig0), length(theta0)) #1st-order derivative of lav_matrix_vech(Sigma)

  ##derivative for Lambda
  for (i in 1 : p){
    d1 = matrix(0, p, m)
    col = ceiling(i*m/p)
    d1[i, col] = 1
    d1t = d1%*%phl+lph%*%t(d1)
    dsigma[,,i] = d1t
    d.vechS[,i] = lav_matrix_vech(d1t)
  }

  ##derivative for Phi
  for (i in 1 : (m*(m+1)/2)){
    d1 = diag(0, m)
    d1[lower.tri(d1, diag=T)][i] = 1
    d1 = d1 + t(d1) - diag(diag(d1), m)
    d1t = Lambda%*%d1%*%t(Lambda)
    dsigma[,,(p+i)] = d1t
    d.vechS[,(p+i)] = lav_matrix_vech(d1t)
  }

  ##derivative for psi
  for (i in 1 : p){
    d1 = diag(0, p)
    d1[i,i] = 1
    dsigma[,,(p+m*(m+1)/2+i)] = d1
    d.vechS[,(p+m*(m+1)/2+i)] = lav_matrix_vech(d1)
  }

  return(list(Sigma0 = Sigma0, vsig0 = vsig0, dsigma = dsigma, d.vechS = d.vechS))
}

## =======================================================
## 2.4 M-estimates of Sigma amd Mu with Huber-type weights
## =======================================================
M.est = function(data, alpha=0.1){
  n = nrow(data); p = ncol(data)
  S0 = cov(data)*(n-1)/n
  mu0 = colMeans(data)

  r2 = qchisq(1-alpha,p)
  r = sqrt(r2)
  kappa = ( p*pchisq(r2, p+2) + r2*alpha )/p

  ep = 1e-6  ## precision
  max.it = 1000
  dt = 1; n_it = 1

  while (dt>ep && n_it <= max.it){
    d = sqrt(mahalanobis(data, mu0, S0))
    w1i = ifelse(d<=r, 1, r/d)
    w2i = w1i^2/kappa
    mu1 = colSums(w1i*data)/sum(w1i)
    crspd = lapply(1:n, function(i) w2i[i]*((data[i,]-mu0)%*%t(data[i,]-mu0)))
    S1 = Reduce('+', crspd)/n
    dt = max(c(abs(mu1-mu0), abs(S1-S0)))
    mu0 = mu1; S0 = S1; n_it = n_it + 1
  }
  if (n_it>=max.it) warning("The maximum number of iteration was exceeded. Please increase max.it in the input.")
  return(list(mu.M = mu0, Sig.M = S0, weight = cbind(w1i, w2i)))
}

## ================================================================================
## 2.5 Fisher scoring for computing T_ml and T_rml
## S=NULL:if S is provided (e.g. M-estimates), theta_hat and statistics will change
## Note!!! Double check if mu.M or regular mu should be used for Gamma in Trml
## fix.sd: fix factor variances in estimation; otherwise, fix 1st loading of each factor
## ================================================================================
Fisher = function(data, m=3, S=NULL, fix.sd = FALSE, print.out = FALSE){
  data = as.matrix(data)
  n = nrow(data)
  p = ncol(data)
  df = p*(p+1)/2-p*2-m*(m-1)/2

  if (is.null(S)){            #regular S is used
    S = cov(data)*(n-1)/n
  }
  vs = lav_matrix_vech(S)
  theta0 = initial(S, m)    #initial values
  dup = rsem.DP(p)       #duplication matrix

  ep = 1E-10
  ep1 = 1E-15
  itr = 1000 # Iteration limit
  idiv = 0  # nonconvergence due to bad fit

  cor.ind = rep(p+1, m)
  for (k in 2:m){
    cor.ind[k] = cor.ind[k-1] + m + 2 - k
  }

  for (i in 1 : itr+1){
    if (i>itr){idiv = idiv+1; break}
    if (fix.sd){
      theta0[cor.ind] = 1 # this was 10, 13, 15 so I figured this corresponds to factor correlations so I adjusted it for p = 15 -Brenna
      deriv = sigdsig(theta0, p, m)               # score function
      d.vechS = deriv$d.vechS[,-cor.ind]   #this was 10, 13, 15 so I adjusted for p = 15 -Brenna   # sigma dot
    } else {                                      # default in lavaan
      theta0[ seq(1,p,by=p/m) ] = 1 # I changed this so it varies with p - Brenna
      deriv = sigdsig(theta0, p, m)               # score function
      d.vechS = deriv$d.vechS[,-seq(1,p,by=p/m)] # I thought this was from first loadings since it was 1, 4, 7 so I adjusted for p -Brenna        # sigma dot
    }

    Sigma = deriv$Sigma0   # model-implied cov matrix at theta0
    Sigin = ginv(Sigma)   # model-implied cov matrix inverse
    krok = Sigin%x%Sigin    #krokner product
    V = 0.5*t(dup)%*%krok%*%dup # W MATRIX in the article

    dswe = t(d.vechS)%*%V      #outter term
    dwd = dswe%*%d.vechS       #negative second order derivative
    ddval = eigen(dwd)$values
    #if (tail(ddval,1)<ep1){idiv = idiv+1; break}

    stdi = ginv(dwd)
    vsig = lav_matrix_vech(Sigma)
    eresdu = vs-vsig

    delt = stdi%*%dswe%*%eresdu
    dif = max(abs(delt))

    if (fix.sd){
      theta0[-cor.ind] = theta0[-cor.ind] + delt #I changed this to terms of p - this was 10, 13, 15 before -Brenna
    } else {
      theta0[-seq(1,p,by=p/m)] = theta0[-seq(1,p,by=p/m)] + delt #also changed in terms of p -Brenna
    }

    if(dif<ep) break

    if (print.out){ cat(paste0("iteration  = ",i,', diff = ', dif), ', theta = ', round(t(theta0), 3), '\n')}
  }

  ##calculate sd with information matrix = sqrt(diagnal element over n-1)
  # se of parameters and its pvalue
  SE = matrix(NA, length(theta0)-m, 4); colnames(SE) = c('theta','se','zvalue','p-value')
  if (fix.sd){SE[,1] = theta0[-cor.ind]} else {SE[,1] = theta0[-seq(1,p,by=p/m)]}
  SE[,2] = sqrt(diag(stdi)/(n-1))
  SE[,3] = SE[,1]/SE[,2]
  SE[,4] = 1-pnorm(SE[,3])

  ##Statistics start here
  Ssigin = S%*%Sigin
  if (det(Ssigin)<0){idiv = idiv+1}
  #likelihood statistics
  fml = sum(diag(Ssigin)) - log(det(Ssigin)) - p
  Tml = (n-1)*fml
  pml = 1-pchisq(Tml, df)
  #HGamma matrix
  Gamma = get.gamma(data)
  Hmatr = V-t(dswe)%*%stdi%*%dswe
  HGamma = Hmatr%*%Gamma
  tr = sum(diag(HGamma)) # = tr(HGamma)_hat
  #CV
  rk = qr(HGamma)$rank #rank(HGamma)
  alphas = eigen(HGamma)$values[1:rk]
  CV = sd(alphas)/mean(alphas)
  #satorra-bentler
  constr = tr/df
  Trml = Tml/constr
  prml = 1-pchisq(Trml, df)

  stat = matrix(c(n, df, Tml, pml, Trml, prml, tr, Re(CV), idiv), 1)
  colnames(stat) = c('n', 'df', 'T_ml', 'p_ml', 'T_rml', 'p_rml', 'trace', 'CV', 'noncvg')

  return(list(theta0 = theta0, SE = SE, stat = stat))
}

## =================================================================
## 3.1 Compute all sorts of effect size
## F.obj: object from Fisher() function; ind=3: Tml; ind=5: T4ml;
## =================================================================

delta.hat = function(F.obj, ind=3){return(F.obj$stat[ind]-F.obj$stat[2])}

delta_D_hat = function(F.obj, ind=3){return(F.obj$stat[ind]-F.obj$stat[7])}

delta_D_tilda = function(data, B=200, ind=3, seed=100){
  data = as.matrix(data)
  n = nrow(data); p = ncol(data)

  set.seed(seed); theta.tilda = c(runif(p, 0.1, 2), 1.5, 0.2, 0.2, 1.5, 0.2, 1.5, runif(p, 0.5, 2)) #any admissible theta
  Sig.tilda = gen.popcov(theta.tilda, p=15, m=3)
  S = cov(data)*(n-1)/n
  S_12 = (eigen(S)$vector) %*% diag(sqrt(eigen(S)$values)) %*% t(eigen(S)$vector)
  Sig_12 = (eigen(Sig.tilda)$vector) %*% diag(sqrt(eigen(Sig.tilda)$values)) %*% t(eigen(Sig.tilda)$vector)

  y = t(Sig_12 %*% solve(S_12) %*% t(data))

  set.seed(seed)
  seed.bank = sample(1:1E+6, B)
  stat_B = rep();
  for (b in 1:B){
    set.seed(seed.bank[b]) #set seeds so the results are replicable
    y_b = y[sample(1:n, replace = T),]
    stat_B[b] = Fisher(y_b)$stat[ind]
  }
  T_bar_star = mean(stat_B)

  es = Fisher(data)$stat[ind]-T_bar_star
  return(es)}

## =================================================================
## 3.2 Confidence intervals of delta_D_tilda
## Since computing tau_D_hat and ci both require nested bootstrap (or two-step bootstrap), they are combined into one single function, can be seprated if need be
## B2 = B0 in the article; can be super slow if B1 and B2 are large
## Note!!! This function is 95% complete since more clarification are needed on how to obtain tau_D_a in equ 4.3 and Sig_a used in Algorithm II
## =================================================================

tau_D_hat = function(data, B1=1000, B2=200, ind=3, seed=100, alpha = 0.025, ci='percent'){
  data = as.matrix(data)
  n = nrow(data); p = ncol(data)

  set.seed(seed); theta.tilda = c(runif(p, 0.1, 2), 1.5, 0.2, 0.2, 1.5, 0.2, 1.5, runif(p, 0.5, 2)) #any admissible theta
  Sig.tilda = gen.popcov(theta.tilda, p=15, m=3)
  Sig_a               #? equals Sig_c, as described in Section 6 of Yuan, 2004
  S = cov(data)*(n-1)/n
  S_12 = (eigen(S)$vector) %*% diag(sqrt(eigen(S)$values)) %*% t(eigen(S)$vector)
  Sig_12 = (eigen(Sig.tilda)$vector) %*% diag(sqrt(eigen(Sig.tilda)$values)) %*% t(eigen(Sig.tilda)$vector)
  Sig_a_12 = (eigen(Sig_a)$vector) %*% diag(sqrt(eigen(Sig_a)$values)) %*% t(eigen(Sig_a)$vector)

  x_a = t(Sig_a_12 %*% solve(S_12) %*% t(data)) #transformed data under Ha

  set.seed(seed)
  seed.bank = sample(1:1E+5, B1)
  stat_B = rep(); stat_BB = matrix(NA, B1, B2)
  for (b in 1:B1){
    set.seed(seed.bank[b])
    x_b = x_a[sample(1:n, replace = T),]
    stat_B[b] = Fisher(x_b)$stat[ind]         #Alg II step 1
    S_b = cov(x_b)*(n-1)/n
    S_12_b = (eigen(S_b)$vector) %*% diag(sqrt(eigen(S_b)$values)) %*% t(eigen(S_b)$vector)           #Equ 4.1
    y_b = t(Sig_12 %*% solve(S_12_b) %*% t(x_b))       #Alg II step 2
    for (j in 1:B2){
      set.seed(2*seed.bank[b]+7*j)
      y_bj = y_b[sample(1:n, replace = T),]
      stat_BB[b, j] = Fisher(y_bj)$stat[ind]         #T_bj_dot_dot
    }
  }

  d.tld = delta_D_tilda(data, ind)
  d.star.b = stat_B - rowMeans(stat_BB)   #Alg II step 3
  d.star.dot = mean(d.star.b)             #Alg II step 4
  bias = d.star.dot - tau_D_a            #Equ 4.2
  tau_D = d.tld - bias                    #Equ 4.3

  CI = NULL
  if (ci=='percent'){
    delta.ordered = sort(d.star.b-d.star.dot+d.tld)
    perc.ci = quantile(delta.ordered, probs = c(alpha, 1-alpha))
    return(list(tau_D=tau_D, perc.ci=perc.ci))
  } else if (ci=='BCa'){
    delta.ordered = sort(d.star.b-d.star.dot+d.tld)
    z0hat = qnorm(sum(delta.ordered < d.tld)/B1)
    jack.delta = sapply(1:n, function(i) delta_D_tilda(data[-i,], ind))  #jackknife
    ahat <- (-1/6) * sum((jack.delta - mean(jack.delta)) ^ 3) / (sum((jack.delta - mean(jack.delta)) ^ 2) ^ 1.5)
    alpha1 <- pnorm(z0hat + (z0hat + qnorm(alpha)) / (1 - ahat * (z0hat + qnorm(alpha))))
    alpha2 <- pnorm(z0hat + (z0hat + qnorm(1 - alpha)) / (1 - ahat * (z0hat + qnorm(1 - alpha))))
    BCa.ci = quantile(delta.ordered, probs = c(alpha1, alpha2))
    return(list(tau_D=tau_D, BCa.ci=BCa.ci))
  } else {
    warning("Other types of confidence interval has not been developed")
    return(list(tau_D=tau_D))
  }
}

## =================================================================
## 4.1 Submissing function do.one1
## =================================================================

do.one1 <- function(dist, n, abc, est, nrep){
  if (dist=='norm'){
    fun = gen.data
  } else if (dist=='t'){
    fun = gen.tdata
  } else if (dist=='exp'){
    fun = gen.exp.data
  } else if (dist=='mix1'){
    fun = gen.mix.data1
  } else if (dist=='mix2'){
    fun = gen.mix.data2
  } else if (dist=='mix3'){
    fun = gen.mix.data3
  } else if (dist=='elip'){
    fun = gen.elip.data
  } else if (dist=='nonorm'){
    fun = gen.nonormal1
  } else if (dist=='unif'){
    fun = gen.uniform
  }


  # Assume the data under H0
  Sigma.H0 = gen.popcov(true.theta, p=p, m=m, abc=0)
  dat.H0 = fun(Sigma.H0, n = n, p=p, nrep = nrep, seed = 6*n)

  # Data under the alternative
  Sigma_abc = gen.popcov(true.theta, p=p, m=m, abc=abc)
  DATA = fun(Sigma_abc, n = n, p = p, nrep = nrep, seed = 8*n)

  # Data under H0 transformed by bootstrap
  Sig0_h = (eigen(Sigma.H0)$vector) %*% diag(sqrt(eigen(Sigma.H0)$values)) %*% t(eigen(Sigma.H0)$vector)
  Siga_hinv = (eigen(Sigma_abc)$vector) %*% diag(1/sqrt(eigen(Sigma_abc)$values)) %*% t(eigen(Sigma_abc)$vector)
  for (ii in 1:nrep){
    dat.H0[[ii]] = DATA[[ii]] %*% Siga_hinv %*% Sig0_h
  }

  T_H1 = T_H0 = matrix(NA, nrep, 9)
  if (est=='ML'){
    for (ii in 1:nrep){
      cat('dist =', dist, 'n =', n, 'abc =', abc, 'ii =', ii, '\n')
      ff0=Fisher(dat.H0[[ii]])
      ff=Fisher(DATA[[ii]])
      T_H0[ii, ] = ff0$stat
      T_H1[ii, ] = ff$stat
    }
  } else if (est=='M-est'){
    for (ii in 1:nrep){
      cat('dist =', dist, 'n =', n, 'abc =', abc, 'ii =', ii, '\n')
      Sig.M0 = M.est(dat.H0[[ii]], alpha = 0.1)$Sig.M
      Sig.M = M.est(DATA[[ii]], alpha = 0.1)$Sig.M
      ff0=Fisher(dat.H0[[ii]], S=Sig.M0)
      ff=Fisher(DATA[[ii]], S=Sig.M)
      T_H0[ii, ] = ff0$stat
      T_H1[ii, ] = ff$stat
    }
  }

  ncvg0 = which(T_H0[,9]==0)
  ncvg1 = which(T_H1[,9]==0)

  df = T_H0[1,2]
  # scratch #
  T_ml0 = rep(NA, nrep) ; T_ml1 = rep(NA, nrep)
  T_rml0 = rep(NA, nrep) ; T_rml1 = rep(NA, nrep)
  tr0 = rep(NA, nrep) ; tr1 = rep(NA, nrep)
  
  T_ml0[ncvg0] = T_H0[ncvg0,3] ; T_ml1[ncvg1] = T_H1[ncvg1,3]
  T_rml0[ncvg0] = T_H0[ncvg0,5]; T_rml1[ncvg1] = T_H1[ncvg1,5]
  tr0[ncvg0] = T_H0[ncvg0,7]; tr1[ncvg1] = T_H1[ncvg1,7]
  ########
 # T_ml0 = T_H0[ncvg0,3];  T_ml1 = T_H1[ncvg1,3]
  #T_rml0 = T_H0[ncvg0,5]; T_rml1 = T_H1[ncvg1,5]
 # tr0 = T_H0[ncvg0,7]; tr1 = T_H1[ncvg1,7]
  T_true = Fisher(DATA[[1]], S=Sigma_abc)$stat[3]
  # with population data generation covariance matrix known (Sigma_abc)
  
  fmlo = sqrt(T_true/(n-1))
  fmlo_hat = sign(T_true-df)*sqrt(abs(T_true-df))/(n-1)

  ES1 = 2*(mean(T_ml1, na.rm = T)-mean(T_ml0, na.rm = T))/sqrt((n-1)*(var(T_ml1, na.rm = T) - 2*df))
  ES2_1 = mean(sqrt((T_ml1-df)/(n-1)), na.rm=T)
  sd2_1 = sd(sqrt((T_ml1-df)/(n-1)), na.rm=T)
  ES2_2 = sign(T_ml1-df)*mean(sqrt(abs(T_ml1-df)/(n-1)), na.rm = T)
  sd2_2 = sd(sqrt(abs(T_ml1-df)/(n-1)), na.rm = T)
  ES2_3 = mean(sqrt(apply(rbind(T_ml1-df, 0), 2, max)/(n-1)), na.rm = T)
  sd2_3 = sd(sqrt(apply(rbind(T_ml1-df, 0), 2, max)/(n-1)), na.rm = T)
  ES3_1 = sign(mean(T_ml1, na.rm = T) - mean(T_ml0, na.rm = T))*sqrt(abs((mean(T_ml1, na.rm = T) - mean(T_ml0, na.rm = T))/(n-1)))
  ES3_2 = max(0, ES3_1)

  ES4_1 = mean(sqrt((T_ml1-tr0)/(n-1)), na.rm=T)
  sd4_1 = sd(sqrt((T_ml1-tr0)/(n-1)), na.rm=T)
  ES4_2 = sign(T_ml1-tr0)*mean(sqrt(abs(T_ml1-tr0)/(n-1)), na.rm = T)
  sd4_2 = sd(sqrt(abs(T_ml1-tr0)/(n-1)), na.rm = T)
  ES4_3 = mean(sqrt(apply(rbind(T_ml1-tr0, 0), 2, max)/(n-1)), na.rm = T)
  sd4_3 = sd(sqrt(apply(rbind(T_ml1-tr0, 0), 2, max)/(n-1)), na.rm = T)
  ES5_1 = mean(sqrt((T_rml1-df)/(n-1)), na.rm=T)
  sd5_1 = sd(sqrt((T_rml1-df)/(n-1)), na.rm=T)
  ES5_2 = sign(T_rml1-df)*mean(sqrt(abs(T_rml1-df)/(n-1)), na.rm = T)
  sd5_2 = sd(sqrt(abs(T_rml1-df)/(n-1)), na.rm = T)
  ES5_3 = mean(sqrt(apply(rbind(T_rml1-df, 0), 2, max)/(n-1)), na.rm = T)
  sd5_3 = sd(sqrt(apply(rbind(T_rml1-df, 0), 2, max)/(n-1)), na.rm = T)
  ES6_1 = sign(mean(T_rml1, na.rm = T) - mean(T_rml0, na.rm = T))*sqrt(abs((mean(T_rml1, na.rm = T) - mean(T_rml0, na.rm = T))/(n-1)))
  ES6_2 = max(0, ES6_1)

  nES1_1 = mean((T_ml1-df)/sqrt(2*df), na.rm = T)
  nES1_2 = mean((T_ml1-df)/sd(T_ml0), na.rm = T)
  nES1_3 = mean((T_ml1-df)/sqrt(2*tr0), na.rm = T)
  nES2_1 = mean((T_ml1-T_ml0)/sqrt(2*df), na.rm = T)
  nES2_2 = mean((T_ml1-T_ml0)/sd(T_ml0), na.rm = T)
  nES2_3 = mean((T_ml1-T_ml0)/sqrt(2*tr0), na.rm = T)
  nES3_1 = mean((T_ml1-tr0)/sqrt(2*df), na.rm = T)
  nES3_2 = mean((T_ml1-tr0)/sd(T_ml0), na.rm = T)
  nES3_3 = mean((T_ml1-tr0)/sqrt(2*tr0), na.rm = T)
  nES4_1 = mean((T_rml1-df)/sqrt(2*df), na.rm = T)
  nES4_2 = mean((T_rml1-df)/sd(T_rml0), na.rm = T)
  nES5_1 = mean((T_rml1-T_rml0)/sqrt(2*df), na.rm = T)
  nES5_2 = mean((T_rml1-T_rml0)/sd(T_rml0), na.rm = T)

  sd.nES1_1 = sd((T_ml1-df)/sqrt(2*df), na.rm = T)
  sd.nES1_2 = sd((T_ml1-df)/sd(T_ml0), na.rm = T)
  sd.nES1_3 = sd((T_ml1-df)/sqrt(2*tr0), na.rm = T)
  sd.nES2_1 = sd((T_ml1-T_ml0)/sqrt(2*df), na.rm = T)
  sd.nES2_2 = sd((T_ml1-T_ml0)/sd(T_ml0), na.rm = T)
  sd.nES2_3 = sd((T_ml1-T_ml0)/sqrt(2*tr0), na.rm = T)
  sd.nES3_1 = sd((T_ml1-tr0)/sqrt(2*df), na.rm = T)
  sd.nES3_2 = sd((T_ml1-tr0)/sd(T_ml0), na.rm = T)
  sd.nES3_3 = sd((T_ml1-tr0)/sqrt(2*tr0), na.rm = T)
  sd.nES4_1 = sd((T_rml1-df)/sqrt(2*df), na.rm = T)
  sd.nES4_2 = sd((T_rml1-df)/sd(T_rml0), na.rm = T)
  sd.nES5_1 = sd((T_rml1-T_rml0)/sqrt(2*df), na.rm = T)
  sd.nES5_2 = sd((T_rml1-T_rml0)/sd(T_rml0), na.rm = T)
  
  Percent = (mean(T_ml1, na.rm = T) - mean(T_ml0, na.rm = T))/mean(T_ml0, na.rm = T)

  data.frame(fmlo, fmlo_hat, ES1, ES2_1, ES2_2, ES2_3, ES3_1, ES3_2, ES4_1, ES4_2, ES4_3, ES5_1, ES5_2, ES5_3, ES6_1, ES6_2, nES1_1, nES1_2, nES1_3, nES2_1, nES2_2, nES2_3, nES3_1, nES3_2, nES3_3, nES4_1, nES4_2, nES5_1, nES5_2, Percent, sd2_1, sd2_2, sd2_3, sd4_1, sd4_2, sd4_3, sd5_1, sd5_2, sd5_3, sd.nES1_1, sd.nES1_2, sd.nES1_3, sd.nES2_1, sd.nES2_2, sd.nES2_3, sd.nES3_1, sd.nES3_2, sd.nES3_3, sd.nES4_1, sd.nES4_2, sd.nES5_1, sd.nES5_2, nrep, ncvg0=length(ncvg0), ncvg1=length(ncvg1))
}

#square root of:
#1) (T_ml-df)/(N-1) (ES2)
#2) [T_ml-E(T_ml|H_0)]/(N-1) (ES3)
#3) [T_ml-tr(H\Gamma)]/(N-1) are based on mean differences via T_ml=(N-1)F_ml, and the standardization is implicitly implied in the formulation of F_ml. (ES4)
#4) (T_rml-df)/(N-1) (ES5)
#5) [T_rml-E(T_rml|H_0)]/(N-1) are based on mean differences via T_rml=(N-1)F_rml, and the standardization is implicitly implied in the formulation of F_rml. (ES6)
#
#no square root of:
#6) (T_ml-df)/(2df)^{1/2} (nES1)
#7) [E(T_ml|H_1)-E(T_ml|H_0)]/SD(T|H_0) (nES2)
#8) [T_ml-tr(H\Gamma)]/[2tr{(H\Gamma)}]^{1/2} are based on standardized mean difference of T_ml, and use the SD of (T_ml|H_0) as the scale (denominator) for comparison. (nES3)
#
#9) (T_rml-df)/(2df)^{1/2} (nES4)
#10) [E(T_rml|H_1)-E(T_rml|H_0)]/SD(T|H_0) (nES5)
#(different versions of nES are created by changing the denominators)

## ====================================================================
## Part X: Separation between H0 and Ha using CV=sd(delta_D)/mean(delta_D)
## Note!!! This part is temporarily Deprecated
## ====================================================================

#compare with lavaan
#colnames(data) = c('x1', 'x2', 'x3', 'x4', 'x5', 'x6', 'x7', 'x8', 'x9')
#test=cfa(model = Ho.model, dat = data, test="Satorra.Bentler")
#Ho.model = '
#f1 =~ x1 + x2 + x3
#f2 =~ x4 + x5 + x6
#f3 =~ x7 + x8 + x9
#'
