###########################################################################
###==== Mosaic Monte Carlo: A new method of simulation design 
###                         to improve generalizability of findings ====###
###########################################################################

# function to generate data from a regression model
gen.reg = function(n = 400, coef.vec, seed = 1, nrep = 1000, n.pred, corr, error.var = 9){
  library(mvtnorm)
  # Generates a list of normal datasets for n.pred dependent variables and 1 outcome
  # coef.vec are beta coefficients in regression
  set.seed(seed) #set seeds so the results are replicable
  sig = diag(n.pred)
  sig[lower.tri(sig)] = corr
  sig[upper.tri(sig)] <- t(sig)[upper.tri(t(sig))]
  x = mvtnorm::rmvnorm(n, mean = rep(0, n.pred), sigma = sig)
  dat = list()
  for(k in 1:nrep){
    e_i = rnorm(n, mean = 0, sd = sqrt(error.var))
    y =  cbind(1,x)%*%coef.vec + e_i
    dat[[k]] = cbind(y,x)
    colnames(dat[[k]]) = c('y',paste('x',1:n.pred, sep = ''))
  }
  return(dat)
}