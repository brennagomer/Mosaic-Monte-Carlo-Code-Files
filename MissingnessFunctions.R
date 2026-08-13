############################################
###====  Generating Missing Values   ====###
############################################
# This code includes general missingness functions
#==========================================#
# last modified by Brenna, February 9, 2021
# more flexible arguments/specifications for getmisspars()
#==========================================#
# last modified by Brenna, November 18, 2020
# created file
#==========================================#
#============ Table of Contents ============#
# 1. Libraries and Functions
#===========================================#

####===== 1. Libraries and Functions =====####
library(mvtnorm)

### Missing Data Functions ###

# Generates probability of missing values for one variable 
p.miss = function(data, misspars, functionalform = 'logistic'){
  # pars =  (psi0, psi1, psi2, ...), where psi0 is the intercept
  # functional form: specify if want to use logistic or probit model for missingness process
  # Generates probability of missing values for one variable 
  z = misspars[1] + data%*%misspars[-1]  # Term inside the exponent
  if(functionalform=='logistic'){
  p = exp(z)/(1+exp(z)) # logistic function
  }
  if(functionalform=='probit'){
    p = pnorm(z) # probit
  }
  return(p)
}

missing = function(data, prob.miss, seed = 100){
  # generates missing data indicator using bernoulli distribution and prob.miss
  set.seed(seed) 
  seed.bank = sample(1:1E+6, nrow(data))
  m = NULL
  for(i in 1:nrow(data)){
    set.seed(seed.bank[i])
    m[i] = rbinom(n=1, size = 1, prob.miss[i])
  }
  return(m)
}

# generates missing values for one variable in 1 dataset
gen.mdat = function(data, m.var, misspars, functionalform = 'logistic', seed = 200){
  # m.var: column of the variable subject to missingness
  # functional form: specify if want to use logistic or probit model for missingness process
  prob.miss = unlist(p.miss(data = data, misspars = misspars, functionalform = functionalform))
  m = missing(data = data, prob.miss = prob.miss, seed = seed)
  mdat = cbind(data[,m.var], m)
  mdat[mdat[,2]==1, 1]=NA
  data[,m.var] = mdat[,1]
  return(data) 
}

# This is a support function for getmisspars()
sketch.pars = function(data, pr, tryit, itr.max, sign, try.int, mnar.ind, include.plot = F, constraints, n.var, miss.col, heavy.var, fixed.int, functionalform){
  # mnar.ind = 1 for MNAR mechanisms, mnar.ind = 0 for MCAR and MAR mechanisms 
  e.p=0 ; itr = 1 ; rec = list() ; crit = T 
  while(crit){
    trypar = rep(tryit*constraints[1], n.var)
    trypar[miss.col] = tryit*mnar.ind
    trypar[-miss.col][heavy.var] = tryit*constraints[2]
    m = gen.mdat(as.matrix(data), m.var = miss.col, misspars = matrix(c(fixed.int, trypar), nrow = 1, ncol = (n.var+1)), functionalform = functionalform)
    e.p = sum(is.na(m[,miss.col]))/nrow(m)
    status = c(e.p, fixed.int, trypar, tryit)
    names(status) = c('Empirical Probability', paste('psi', 0:n.var, sep = ''), 'tryit')
    print(round(status, 5))
    rec[[itr]] = cbind(itr, tryit, e.p)
    colnames(rec[[itr]]) = c('Iteration', 'tryit', 'Empirical Prob')
    continue = T
    if(e.p>=pr){
      continue = F
    }
    crit = ((itr<=itr.max)&(continue)) 
    itr = itr + 1
    tryit = tryit + sign*try.int
  }
  rec = do.call('rbind', rec)
  if(include.plot){
    plot(x = rec[,2], y = rec[,3], xlab = 'Tryit', ylab = 'Empirical Probability', main = paste('Incremental Increase = ', try.int, sep = ''))
  }
  eligible.rows = which(rec[,3]<=pr)
  rec = rec[eligible.rows,]
  if(length(eligible.rows)==1){
    rec = t(as.matrix(rec, ncol = 3))
  }
  max.ind = which(rec[,3] == max(rec[,3]))
  if(length(max.ind)>1){max.ind = max.ind[1]}
  # find parameter values for max.ind tryit value
  final = rec[max.ind,2]
  trypar = rep(final*constraints[1], n.var)
  trypar[miss.col] = final*mnar.ind
  trypar[-miss.col][heavy.var] = final*constraints[2]
  trypar = c(fixed.int, trypar)
  names(trypar) =  paste('psi', 0:n.var, sep = '')
  return(list(Record = rec[max.ind,], MissPars = trypar))
}

# Generate a set of missingness parameters
getmisspars_adaptive = function(data, miss.col, abs.miss, n.var, try.int = .1, sign, trymin = .005, functionalform = 'logistic', fixed.int = -6, heavy.var = 1,
                       mechanisms = c('MCAR', 'MAR', 'Focused MNAR', 'Diffuse MNAR', 'Strong Diffuse MNAR'), include.plot = F,
                       MAR.constraints = c(1/5, 1/3), diffMNAR.constraints = c(1/5, 1/3), strongdiffMNAR.constraints = c(2/3, 4/5)){
  # miss.col: column of the variable subject to missingness, abs.miss: proportion of missing values
  # n.var: total number of variables, trymin: starting value of missingness parameter
  # try.int: how much to increase missingness parameter in an iteration (set to negative value if want small data values to be missing)
  # sign: +1 if large values missing, -1 if small values missing
  # functional form: specify if want to use logistic or probit model for missingness process
  # fixed.int: fixed value of intercept in probit/logistic model for MAR, MNAR mechanisms
  # heavy.var: which variable/column is the one with greatest influence on missingness process
  # mechanisms: which mechanisms want to get missing parameters for
  # MAR.constraints: constraints on psi parameters for identifiability 
  #                 (1. smaller influence from most observed variables, 2. larger influence from 1 observed variable)
  # diffMNAR.constraints, strongdiffMNAR.constraints follow the same thing as MAR.constraints argument
  
  #set-up for miss parameter list
  mcar.comb = NULL ; p.mar = NULL ; foc.mnar = NULL; diff.mnar = NULL ; strongdiff.mnar = NULL
  
  ### Calculate MCAR Missingness Parameters:
  if(any(mechanisms=='MCAR')){
    mcar.comb = cbind(abs.miss, abs.miss, log(abs.miss/(1-abs.miss)), matrix(0, ncol = n.var, nrow = length(abs.miss)))
    colnames(mcar.comb) = c("Prob_Miss", "Empirical_Miss", paste('psi', 0:n.var, sep = ""))
  }
  
  #### Find MAR  ####
  if(any(mechanisms=='MAR')){
    marlist = list() ; eplist = list()
    constraints = MAR.constraints ; mnar.ind = 0
    for(i in 1:length(abs.miss)){
      pr=abs.miss[i]
      # Stage 1: largest increment 
      res = sketch.pars(data = data, pr = pr, tryit = trymin, itr.max = 50,  
                        sign = sign, try.int =  20*pr, mnar.ind = mnar.ind, include.plot = include.plot,
                        constraints = constraints, n.var = n.var, miss.col = miss.col, heavy.var = heavy.var, fixed.int = fixed.int, functionalform = functionalform)
      # Stage 2: lower increment 
      itr.max = 50 ; tryit =  res$Record[2] 
      res = sketch.pars(data = data, pr = pr, tryit =  tryit, itr.max = itr.max, 
                        sign = sign, try.int = 2*pr, mnar.ind = mnar.ind, include.plot = include.plot,
                        constraints = constraints, n.var = n.var, miss.col = miss.col, heavy.var = heavy.var, fixed.int = fixed.int, functionalform = functionalform)
      # Stage 3: lowest increment 
      tryit =  res$Record[2] ; itr.max = 200
      # if(res$Record[2]>pr){tryit = trymin ; itr.max = 200}
      res = sketch.pars(data = data, pr = pr, tryit = tryit, itr.max = itr.max,  
                        sign = sign, try.int = .02*pr, mnar.ind = mnar.ind, include.plot = include.plot,
                        constraints = constraints, n.var = n.var, miss.col = miss.col, heavy.var = heavy.var, fixed.int = fixed.int, functionalform = functionalform)
      
      m = gen.mdat(as.matrix(data), m.var = miss.col, misspars = res$MissPars, functionalform = functionalform)
      e.p = sum(is.na(m[,miss.col]))/nrow(m)
      marlist[[i]] =  res$MissPars
      eplist[[i]] = e.p
    }
    p.mar = do.call('rbind', marlist)
    p.mar = as.data.frame(cbind(abs.miss, unlist(eplist), p.mar))
    names(p.mar) = c("Prob_Miss", "Empirical_Miss", paste('psi', 0:n.var, sep = ''))
  }
  
  #### Find focused MNAR ####
  if(any(mechanisms=='Focused MNAR')){
    mnarlist = list() ; eplist = list()
    constraints = c(0,0) ; mnar.ind = 1 ; 
    for(i in 1:length(abs.miss)){
      pr=abs.miss[i]
      # Stage 1: largest increment 
      res = sketch.pars(data = data, pr = pr, tryit = trymin, itr.max = 50, 
                        sign = sign, try.int =  20*pr, mnar.ind = mnar.ind, include.plot = include.plot,
                        constraints = constraints, n.var = n.var, miss.col = miss.col, heavy.var = heavy.var, fixed.int = fixed.int, functionalform = functionalform)
      # Stage 2: lower increment 
      itr.max = 50 ; tryit =  res$Record[2] 
      res = sketch.pars(data = data, pr = pr, tryit =  tryit, itr.max = itr.max, 
                        sign = sign, try.int = 2*pr, mnar.ind = mnar.ind, include.plot = include.plot,
                        constraints = constraints, n.var = n.var, miss.col = miss.col, heavy.var = heavy.var, fixed.int = fixed.int, functionalform = functionalform)
      # Stage 3: lowest increment 
      tryit =  res$Record[2] ; itr.max = 200
      # if(res$Record[2]>pr){tryit = trymin ; itr.max = 200}
      res = sketch.pars(data = data, pr = pr, tryit = tryit, itr.max = itr.max, 
                        sign = sign, try.int = .02*pr, mnar.ind = mnar.ind, include.plot = include.plot,
                        constraints = constraints, n.var = n.var, miss.col = miss.col, heavy.var = heavy.var, fixed.int = fixed.int, functionalform = functionalform)
      
      m = gen.mdat(as.matrix(data), m.var = miss.col, misspars = res$MissPars, functionalform = functionalform)
      e.p = sum(is.na(m[,miss.col]))/nrow(m)
      mnarlist[[i]] =  res$MissPars
      eplist[[i]] = e.p
    }
    p.mnar = do.call('rbind', mnarlist)
    p.mnar = as.data.frame(cbind(abs.miss, unlist(eplist), p.mnar))
    names(p.mnar) = c("Prob_Miss", "Empirical_Miss", paste('psi', 0:n.var, sep = ''))
    foc.mnar = p.mnar
  }
  
  #### Find diffuse MNAR  ####
  if(any(mechanisms=='Diffuse MNAR')){
    constraints = diffMNAR.constraints ; mnar.ind = 1
    mnarlist = list() ; eplist = list()
    for(i in 1:length(abs.miss)){
      pr=abs.miss[i]
      # Stage 1: largest increment 
      res = sketch.pars(data = data, pr = pr, tryit = trymin, itr.max = 50, 
                        sign = sign, try.int =  20*pr, mnar.ind = mnar.ind, include.plot = include.plot,
                        constraints = constraints, n.var = n.var, miss.col = miss.col, heavy.var = heavy.var, fixed.int = fixed.int, functionalform = functionalform)
      # Stage 2: lower increment 
      itr.max = 50 ; tryit =  res$Record[2] 
      res = sketch.pars(data = data, pr = pr, tryit =  tryit, itr.max = itr.max,  
                        sign = sign, try.int = 2*pr, mnar.ind = mnar.ind, include.plot = include.plot,
                        constraints = constraints, n.var = n.var, miss.col = miss.col, heavy.var = heavy.var, fixed.int = fixed.int, functionalform = functionalform)
      # Stage 3: lowest increment 
      tryit =  res$Record[2] ; itr.max = 200
      # if(res$Record[2]>pr){tryit = trymin ; itr.max = 200}
      res = sketch.pars(data = data, pr = pr, tryit = tryit, itr.max = itr.max,  
                        sign = sign, try.int = .02*pr, mnar.ind = mnar.ind, include.plot = include.plot,
                        constraints = constraints, n.var = n.var, miss.col = miss.col, heavy.var = heavy.var, fixed.int = fixed.int, functionalform = functionalform)
      
      m = gen.mdat(as.matrix(data), m.var = miss.col, misspars = res$MissPars, functionalform = functionalform)
      e.p = sum(is.na(m[,miss.col]))/nrow(m)
      mnarlist[[i]] =  res$MissPars
      eplist[[i]] = e.p
    }
    p.mnar = do.call('rbind', mnarlist)
    p.mnar = as.data.frame(cbind(abs.miss, unlist(eplist), p.mnar))
    names(p.mnar) = c("Prob_Miss", "Empirical_Miss", paste('psi', 0:n.var, sep = ''))
    diff.mnar = p.mnar
  }
  
  #### Increase the strength of diffuse MNAR ####
  if(any(mechanisms=='Strong Diffuse MNAR')){
    mnarlist = list() ; eplist = list()
    constraints = strongdiffMNAR.constraints ; mnar.ind = 1
    for(i in 1:length(abs.miss)){
      pr=abs.miss[i]
      # Stage 1: largest increment 
      res = sketch.pars(data = data, pr = pr, tryit = trymin, itr.max = 50,  
                        sign = sign, try.int =  20*pr, mnar.ind = mnar.ind, include.plot = include.plot,
                        constraints = constraints, n.var = n.var, miss.col = miss.col, heavy.var = heavy.var, fixed.int = fixed.int, functionalform = functionalform)
      # Stage 2: lower increment 
      itr.max = 50 ; tryit =  res$Record[2] 
      res = sketch.pars(data = data, pr = pr, tryit =  tryit, itr.max = itr.max, 
                        sign = sign, try.int = 2*pr, mnar.ind = mnar.ind, include.plot = include.plot,
                        constraints = constraints, n.var = n.var, miss.col = miss.col, heavy.var = heavy.var, fixed.int = fixed.int, functionalform = functionalform)
      # Stage 3: lowest increment 
      tryit =  res$Record[2] ; itr.max = 200
      # if(res$Record[2]>pr){tryit = trymin ; itr.max = 200}
      res = sketch.pars(data = data, pr = pr, tryit = tryit, itr.max = itr.max,  
                        sign = sign, try.int = .02*pr, mnar.ind = mnar.ind, include.plot = include.plot,
                        constraints = constraints, n.var = n.var, miss.col = miss.col, heavy.var = heavy.var, fixed.int = fixed.int, functionalform = functionalform)
      
      m = gen.mdat(as.matrix(data), m.var = miss.col, misspars = res$MissPars, functionalform = functionalform)
      e.p = sum(is.na(m[,miss.col]))/nrow(m)
      mnarlist[[i]] =  res$MissPars
      eplist[[i]] = e.p
    }
    p.mnar = do.call('rbind', mnarlist)
    p.mnar = as.data.frame(cbind(abs.miss, unlist(eplist), p.mnar))
    names(p.mnar) = c("Prob_Miss", "Empirical_Miss", paste('psi', 0:n.var, sep = ''))
    strongdiff.mnar = p.mnar
  }
  
  pars = list(MCAR = mcar.comb, MAR = p.mar, Focused.MNAR = foc.mnar, Diffuse.MNAR = diff.mnar, StrongDiffuse.MNAR = strongdiff.mnar)
  pars = pars[lapply(pars, is.null)==FALSE] # only include mechanisms considered
  return(pars)
}

# Generate a set of missingness parameters (old version, not adaptive)
getmisspars_old_version = function(data, miss.col, abs.miss, n.var, try.int = .1, trymin = .005, functionalform = 'logistic', fixed.int = -6, heavy.var = 1,
                       mechanisms = c('MCAR', 'MAR', 'Focused MNAR', 'Diffuse MNAR', 'Strong Diffuse MNAR'),
                       MAR.constraints = c(1/5, 1/3), diffMNAR.constraints = c(1/5, 1/3), strongdiffMNAR.constraints = c(2/3, 4/5), warn.thresh = .01){
  # miss.col: column of the variable subject to missingness, abs.miss: proportion of missing values
  # n.var: total number of variables, trymin: starting value of missingness parameter
  # try.int: how much to increase missingness parameter in an iteration (set to negative value if want small data values to be missing)
  # functional form: specify if want to use logistic or probit model for missingness process
  # fixed.int: fixed value of intercept in probit/logistic model for MAR, MNAR mechanisms
  # heavy.var: which variable/column is the one with greatest influence on missingness process
  # mechanisms: which mechanisms want to get missing parameters for
  # MAR.constraints: constraints on psi parameters for identifiability 
  #                 (1. smaller influence from most observed variables, 2. larger influence from 1 observed variable)
  # diffMNAR.constraints, strongdiffMNAR.constraints follow the same thing as MAR.constraints argument

  #set-up for miss parameter list
  mcar.comb = NULL ; p.mar = NULL ; foc.mnar = NULL; diff.mnar = NULL ; strongdiff.mnar = NULL
 
   ### Calculate MCAR Missingness Parameters:
  if(any(mechanisms=='MCAR')){
  mcar.comb = cbind(abs.miss, abs.miss, log(abs.miss/(1-abs.miss)), matrix(0, ncol = n.var, nrow = length(abs.miss)))
  colnames(mcar.comb) = c("Prob_Miss", "Empirical_Miss", paste('psi', 0:n.var, sep = ""))
  }
  
  #### Find MAR  ####
  if(any(mechanisms=='MAR')){
  marlist = list() ; eplist = list()
  for(i in 1:length(abs.miss)){
    pr=abs.miss[i]
    tryit = trymin ; e.p=0
    while(e.p<pr){
      tryit = tryit + try.int
      trymar = rep(tryit*MAR.constraints[1], n.var) # constraints
      trymar[miss.col] = 0
      trymar[-miss.col][heavy.var] = tryit*MAR.constraints[2] # constraints
      m = gen.mdat(as.matrix(data), m.var = miss.col, misspars = matrix(c(fixed.int, trymar), nrow = 1, ncol = (n.var+1)), functionalform = functionalform)
      e.p = sum(is.na(m[,miss.col]))/nrow(m)
      print(c(e.p, trymar))
    }
    marlist[[i]] = matrix(c(fixed.int, trymar), nrow = 1, ncol = (n.var+1))
    eplist[[i]] = e.p
  }
  p.mar = do.call('rbind', marlist)
  p.mar = as.data.frame(cbind(abs.miss, unlist(eplist), p.mar))
  names(p.mar) = c("Prob_Miss", "Empirical_Miss", paste('psi', 0:n.var, sep = ''))
  }
  
  #### Find focused MNAR ####
  if(any(mechanisms=='Focused MNAR')){
  mnarlist = list() ; eplist = list()
  for(i in 1:length(abs.miss)){
    pr=abs.miss[i]
    tryit = trymin ; e.p=0
    while(e.p<pr){
      tryit = tryit + try.int
      trymnar = rep(0, n.var)
      trymnar[miss.col] = tryit
      m = gen.mdat(as.matrix(data), m.var = miss.col, misspars = matrix(c(fixed.int, trymnar), nrow = 1, ncol = (n.var+1)), functionalform = functionalform)
      e.p = sum(is.na(m[,miss.col]))/nrow(m)
      print(c(e.p, trymnar))
    }
    mnarlist[[i]] = trymnar
    eplist[[i]] = e.p
  }
  p.mnar = do.call('rbind', mnarlist)
  p.mnar = as.data.frame(cbind(abs.miss, unlist(eplist), fixed.int, p.mnar))
  names(p.mnar) = c("Prob_Miss", "Empirical_Miss",  paste('psi', 0:n.var, sep = ''))
  foc.mnar = p.mnar
  }
  
  #### Find diffuse MNAR  ####
  if(any(mechanisms=='Diffuse MNAR')){
  mnarlist = list() ; eplist = list()
  for(i in 1:length(abs.miss)){
    pr=abs.miss[i]
    tryit = trymin ; e.p=0
    while(e.p<pr){
      tryit = tryit + try.int
      trymnar = rep(tryit*diffMNAR.constraints[1], n.var)
      trymnar[miss.col] = tryit
      trymnar[-miss.col][heavy.var] = tryit*diffMNAR.constraints[2]
      m = gen.mdat(as.matrix(data), m.var = miss.col, misspars = matrix(c(fixed.int, trymnar), nrow = 1, ncol = (n.var+1)), functionalform = functionalform)
      e.p = sum(is.na(m[,miss.col]))/nrow(m)
      print(c(e.p, trymnar))
    }
    mnarlist[[i]] = matrix(c(fixed.int, trymnar), nrow = 1, ncol = (n.var+1))
    eplist[[i]] = e.p
  }
  p.mnar = do.call('rbind', mnarlist)
  p.mnar = as.data.frame(cbind(abs.miss, unlist(eplist), p.mnar))
  names(p.mnar) = c("Prob_Miss", "Empirical_Miss", paste('psi', 0:n.var, sep = ''))
  diff.mnar = p.mnar
  }
  
  #### Increase the strength of diffuse MNAR ####
  if(any(mechanisms=='Strong Diffuse MNAR')){
  mnarlist = list() ; eplist = list()
  for(i in 1:length(abs.miss)){
    pr=abs.miss[i]
    tryit = trymin ; e.p=0
    while(e.p<pr){
      tryit = tryit + try.int
      trymnar = rep(tryit*strongdiffMNAR.constraints[1], n.var)
      trymnar[miss.col] = tryit
      trymnar[-miss.col][heavy.var] = tryit*strongdiffMNAR.constraints[2]
      m = gen.mdat(as.matrix(data), m.var = miss.col, misspars = matrix(c(fixed.int, trymnar), nrow = 1, ncol = (n.var+1)), functionalform = functionalform)
      e.p = sum(is.na(m[,miss.col]))/nrow(m)
    }
    mnarlist[[i]] = matrix(c(fixed.int, trymnar), nrow = 1, ncol = (n.var+1))
    eplist[[i]] = e.p
  }
  p.mnar = do.call('rbind', mnarlist)
  p.mnar = as.data.frame(cbind(abs.miss, unlist(eplist), p.mnar))
  names(p.mnar) = c("Prob_Miss", "Empirical_Miss", paste('psi', 0:n.var, sep = ''))
  strongdiff.mnar = p.mnar
  }
  
  pars = list(MCAR = mcar.comb, MAR = p.mar, Focused.MNAR = foc.mnar, Diffuse.MNAR = diff.mnar, StrongDiffuse.MNAR = strongdiff.mnar)
  pars = pars[lapply(pars, is.null)==FALSE] # only include mechanisms considered
  if(any((pars[[i]][,2] - pars[[i]][,1])>warn.thresh)){
    mech.name = names(pars)[i]
    warn.message = paste('WARNING: Actual missingness exceeds theoretical missingness by more than ', 100*warn.thresh, 
                         '%. Try smaller constraints and/or smaller try.int to get closer to desired value for', sep = '')
    print(paste(warn.message, mech.name, 'mechanism'))
  }
   return(pars)
}

#########################################
### Example on how to use MissingnessFunctions in a simulation study
# can read Gomer & Yuan (2021) in Psych Methods for elaboration on logistic 
# model of missingness and distinctions between focused and diffuse MNAR (and strength of diffuse MNAR)

### below is some runnable code, just uncomment it
#abs.miss = .1 # 10% missingness
#miss.col = 3 # missingness on 3rd column of data
#n.var = 4 # 4 total variables in data 
#sign = + 1 # large values missing

# generate example data
#library(mvtnorm)
#set.seed(1)
#dat = rmvnorm(n = 300, mean = c(0, 0, 0, 0), sigma = matrix(c(1, .3, .4, .2,
#                                                        .3, 1, .5, .25,
#                                                        .4, .5, 1, .6,
#                                                        .2, .25, .6, 1), nrow = 4, ncol = 4, byrow = T))

#pars = getmisspars_adaptive(data = dat, miss.col = miss.col, abs.miss = abs.miss, n.var = n.var, sign = sign)

# generate data from MCAR
# missingness parameters are columns 3:7 for pars$MCAR
#gen.mdat(data = dat, m.var = miss.col, misspars = pars$MCAR[,3:7])

# generate data from MAR
#gen.mdat(data = dat, m.var = miss.col, misspars = as.matrix(pars$MAR[,3:7]))

# generate data from focused MNAR
#gen.mdat(data = dat, m.var = miss.col, misspars = as.matrix(pars$Focused.MNAR[,3:7]))

# generate data from diffuse MNAR
#gen.mdat(data = dat, m.var = miss.col, misspars = as.matrix(pars$Diffuse.MNAR[,3:7]))
