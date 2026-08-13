#########################################################################
###=============  Mosaic Monte Carlo: Example Code ===================###
# Strategy 1 Example: create mosaic first, then run simulation study
# Strategy 2 Example: create mosaic and run simulation simultaneously
#########################################################################
#=======================================================================#
#=================== Table of Contents =================================#
# 1. Libraries and Functions 
# 2. Strategy 1 Example
# 3. Strategy 2 Example
#=======================================================================#
#####===================== 1. Libraries and Functions ================#####
### libraries ###
library(mvtnorm)

### functions ###
# generic function to generate data consistent with a regression model
gen.reg = function(n = 400, coef.vec, seed = 1, nrep = 1000, n.pred, corr, error.var = 9){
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
    dat[[k]] = as.data.frame(cbind(y,x))
    colnames(dat[[k]]) = c('y',paste('x',1:n.pred, sep = ''))
  }
  return(dat)
}

#####===================== 2. Strategy 1 Example =====================#####
# Strategy 1: create the mosaic first, then run the simulation study
# Simulation study goal: calculate relative bias of regression coefficients

# In this example, there are 1000 replications broken up into 50 distinct population models
num.mods = 50 ; nrep = 1000/num.mods

# fixed aspects of the simulation study
samp.size = 400 ; npred = 4

#### pieces of the mosaic (correlation, regression coefficients, error variance) ####

# set boundaries
min.corr = .1 ; max.corr = .6 # range for correlation
min.coef = .25 ; max.coef = 10 # range for regression coefficients
min.errorvar = 4 ; max.errorvar = 49 # range for error variance

# generate predictor correlations and regression coefficients (i.e. mosaic pieces). 
# Note: In this strategy, these values must be saved for later steps
corr = diag(npred)
num.predcorr = length(corr[lower.tri(corr)])

pred.corr = list()
coefs = list()
error.var = list()
for(j in 1:num.mods){
  set.seed(j) # set the seed so results are replicable
    pred.corr[[j]] = runif(n = num.predcorr, min = min.corr, max = max.corr)
  set.seed(j+1000) # distinct seed
    coefs[[j]] = runif(n = npred + 1, min = min.coef, max = max.coef)
  set.seed(j + 2000)
    error.var[[j]] = runif(n = 1, min = min.errorvar, max = max.errorvar)
}

# generate datasets in a nested list (layer 1: specific population models (j). layer 2: replications (k))
dat = list()
for(j in 1:num.mods){
  dat[[j]] = gen.reg(n = samp.size, coef.vec = coefs[[j]], seed = j, nrep = nrep, n.pred = npred, 
                    corr = pred.corr[[j]], error.var = error.var[[j]])
}

#### Conduct a simulation study examining relative bias of regression coefficients ####
# results are also aggregated in this step
rel.bias.j = matrix(0, nrow = num.mods, ncol = npred + 1)
for(j in 1:num.mods){
  coef.est = matrix(0, nrow = nrep, ncol = npred + 1)
    for(k in 1:nrep){
      out = lm(y ~ x1 + x2 + x3 + x4, data = dat[[j]][[k]])
      coef.est[k,] = out$coefficients
    }
  rel.bias.j[j,] = (colSums(coef.est)/nrep - coefs[[j]])/coefs[[j]]
}

### final aggregation of results ###
rel.bias = colSums(rel.bias.j)/num.mods
  names(rel.bias) = paste0('betahat.', 0:npred)
rel.bias

#####===================== 3. Strategy 2 Example =====================#####
## Strategy 2: create the mosaic and run the simulation study simultaneously
# Simulation study goal: calculate relative bias and variance of regression coefficients

# In this example, there are 1000 replications broken up into 50 distinct population models
num.mods = 50 ; nrep = 1000/num.mods

# fixed aspects of the simulation study
samp.size = 400 ; npred = 4 ; error.var = 9 # error.var must be fixed in this example so results are comparable

#### set boundaries for pieces of the mosaic (correlation, regression coefficients) ####
min.corr = .1 ; max.corr = .6 # range for correlation
min.coef = .25 ; max.coef = 10 # range for regression coefficients

corr = diag(npred)
num.predcorr = length(corr[lower.tri(corr)])

#### Conduct a simulation study examining relative bias and variance of regression coefficients ####
# results are also aggregated in this step
rel.bias.j = matrix(0, nrow = num.mods, ncol = npred + 1)
var.j = matrix(0, nrow = num.mods, ncol = npred + 1)
for(j in 1:num.mods){
  
  ### generate peices of mosaic ###
  set.seed(j) # set the seed so results are replicable
    pred.corr = runif(n = num.predcorr, min = min.corr, max = max.corr)
  set.seed(j+1000) # distinct seed
    coefs = runif(n = npred + 1, min = min.coef, max = max.coef)
  
    ### generate datasets ###
    dat = gen.reg(n = samp.size, coef.vec = coefs, seed = j, nrep = nrep, n.pred = npred, 
                       corr = pred.corr, error.var = error.var)
    
    ### calculate desired output for the simulation study
    coef.est = matrix(0, nrow = nrep, ncol = npred + 1)
  for(k in 1:nrep){
    out = lm(y ~ x1 + x2 + x3 + x4, data = dat[[k]])
    coef.est[k,] = out$coefficients
  }
  rel.bias.j[j,] = (colSums(coef.est)/nrep - coefs)/coefs
  var.j[j,] = apply(coef.est, 2, var)
}

#### final aggregation of results ####
rel.bias = colSums(rel.bias.j)/num.mods
  names(rel.bias) = paste0('betahat.', 0:npred)
rel.bias

var.j = colSums(var.j)/num.mods # aggregated empirical variance of regression coefficients
  names(var.j) = paste0('betahat.', 0:npred)
var.j
