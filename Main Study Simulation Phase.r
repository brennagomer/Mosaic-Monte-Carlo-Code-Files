###########################################################################
###==== Mosaic Monte Carlo: A new method of simulation design 
###                         to improve generalizability of findings ====###
###                Main Study: Simulation phase                         ###
###########################################################################
#=========================================================================#
#====================== Table of Contents ================================#
# 1. Libraries and Functions
# 2. Set-up
# 3. Run simulation
#=========================================================================#
####=============== 1. Libraries and Functions ========================####
library(mvtnorm) ; library(parallel) ; library(psych)
source("genRegDat.r")
source("genDatPopMod.r")
source("modFitting.r")

# Function that conducts the simulation for 1 simComb condition (including evaluation steps)
do.one = function(k){
  number.unique.mods = simComb[k,]["number.unique.mods"]
  nrep = rep(simComb[k,]["nrep"], number.unique.mods)
  
  # generate data: Correlated x's
  popDat <- genDatPopMod(n, n.var, y.col, seed1, number.unique.mods, 
                         nrep, min.corr, max.corr, var.e, regCoefMin, regCoefMax)
  
  dat.i = popDat[[1]]
  
  var.betas = list()
  for(m in 1:number.unique.mods){
  x.mat = cbind(1, dat.i[[m]][[1]][,-1]) # get x columns
  true.cov.beta = var.e*solve(t(x.mat)%*%x.mat) # cov(beta) = error.var*(XtX)^-1
  var.betas[[m]] = diag(true.cov.beta)
  }
  var.betas = do.call('rbind', var.betas)
  var.betas = cbind(n, number.unique.mods, 1:number.unique.mods,'True', var.betas)  
      colnames(var.betas) = c("Sample.Size", "Number.Mods", 'Model', 'Value', paste0('Beta', 0:3))

  coefList = popDat[[2]]
  
  ##### Model fitting and testing
  fitMod <- modFitting(dat.i, coefList)
  
  error_df <- fitMod[[1]]
  coef.var <- fitMod[[2]]
  
  ### Bias ###
  bias = colMeans(as.data.frame(do.call('rbind', fitMod[[3]])))

  ## MCSE
  B = 200
  MCSE.bias = matrix(0, nrow = number.unique.mods, ncol = 4)
  MCSE.var = matrix(0, nrow = number.unique.mods, ncol = 4)
  if(number.unique.mods<1000){
  for(i in 1:number.unique.mods){
    MCSE.bias[i,] = apply(fitMod[[3]][[i]], 2, sd)/sqrt(nrow(fitMod[[3]][[i]]))
   
    var.boot = matrix(0, nrow = B, ncol = 4)
    for(b in 1:B){
      set.seed(b)
      boot.ind = sample(1:nrow(fitMod[[4]][[i]]), size = nrow(fitMod[[4]][[i]]), replace = T)
      
      var.boot[b,] = apply(fitMod[[4]][[i]][boot.ind,],2,var)
      
    }
    MCSE.var[i, ] = apply(var.boot, 2, sd)
    
     }
  colnames(MCSE.bias) = colnames(MCSE.var) = colnames(fitMod[[4]][[1]])
  }
  if(number.unique.mods==1000){
    MCSE.bias[i,] = rep(NA, 4)
    MCSE.var[i,] = rep(NA, 4)
    colnames(MCSE.bias) = colnames(MCSE.var) = colnames(fitMod[[4]][[1]])
  }
  ### Variance ###
  coef.var = do.call('rbind',coef.var) # reorganize
  est.var = cbind(n, number.unique.mods, 1:number.unique.mods,'Empirical', coef.var)  
  colnames(est.var) = c("Sample.Size", "Number.Mods", 'Model', 'Value', paste0('Beta', 0:3))
 
  var.out = as.data.frame(rbind(var.betas, est.var))
    var.out[,5:8] = apply(var.out[, 5:8], 2, as.numeric)
    
  var.out = cbind(var.e, var.out)  
    colnames(var.out)[1] = 'Error.Var' 
  file.name = paste0('VarBetasErrorVar', var.e, 'SampSize', n, 'NumberMods', number.unique.mods, 'Seed', l, '.RDS')
  saveRDS(var.out, file.name)
  
  marg.var = apply(do.call('rbind', fitMod[[4]]), 2, var)
  coef.var = colMeans(coef.var) # average coef variance (averaged across distinct models)

  temp1 = as.data.frame(t(matrix(c(var.e, n, simComb[k,1],simComb[k,2], "Bias", bias))))
  colnames(temp1) = c('Error.Var', 'Sample.Size', 'Number.Mods', 'Number.Reps', 'Eval.Crit', 'Beta0', 'Beta1', 'Beta2', 'Beta3')
  
  temp2 = as.data.frame(t(matrix(c(var.e, n, simComb[k,1],simComb[k,2], "Var", coef.var))))
  colnames(temp2) = colnames(temp1)
  
  temp3 = as.data.frame(t(matrix(c(var.e, n, simComb[k,1],simComb[k,2], "Marg Var", marg.var))))
  colnames(temp3) = colnames(temp1)
  
  labs = c(paste('MCSE.bias', c('min', 'max', 'mean', 'median'), sep = '.'),
           paste('MCSE.var', c('min', 'max', 'mean', 'median'), sep = '.'))
 MCSE.res= rbind(rbind(apply(MCSE.bias, 2, min),
        apply(MCSE.bias, 2, max),
        apply(MCSE.bias, 2, mean),
        apply(MCSE.bias, 2, median)),
  
  rbind(apply(MCSE.var, 2, min),
        apply(MCSE.var, 2, max),
        apply(MCSE.var, 2, mean),
        apply(MCSE.var, 2, median)))
  temp4 = data.frame(Error.Var = var.e, Sample.Size = n, Number.Mods = simComb[k,1],
                        Number.Reps = simComb[k, 2], Eval.Crit = labs, MCSE.res)
  colnames(temp4) = colnames(temp1)
  
  res = rbind(temp1, temp2, temp3, temp4)

  return(res)
}

####===================== 2. Set-up simulation study ==========================####
# constant conditions
n.var = 4 ; y.col = 1 

# full simulation factors
sampleSize = c(50, 75, 100, 200, 400)
var.conds = c(9, 25, 100)

simComb <- matrix(
  c(1, 1000,
    10, 1000/10,
    20, 1000/20,
    25, 1000/25,
    40, 1000/40,
    50, 1000/50,
    100, 1000/100,
    1000, 1000/1000
  ),
  ncol = 2,
  byrow = TRUE
)
colnames(simComb) <- c("number.unique.mods", "nrep")

# boundaries for mosaic pieces
min.corr = .1 ; max.corr = .6 
regCoefMin <- 0.25 ; regCoefMax <- 10 

####======================== 3. Run Simulation ===========================####
# run simulation parallelized across cores
n.cores = 10# choose number of cores on machine
## 500 different test runs
for(l in 1:500){
  set.seed(l)
  more.seeds = sample(1:1000, size = 15, replace = FALSE)
  more.seeds = matrix(more.seeds, nrow = 3, ncol = 5)
res.j = list()
for(j in 1:length(var.conds)){
  var.e = var.conds[j]
  res <- c(0)
  seeds = more.seeds[j,]
for(i in 1:length(sampleSize)){
  n = sampleSize[i] # sample size varies now
  seed1 = seeds[i]
  tempRes = mclapply(1:nrow(simComb), do.one, mc.cores = n.cores)
  # reformat results
  tempRes = do.call('rbind',tempRes)
  tempRes[,6:9] = apply(tempRes[,6:9], 2, as.numeric)
  res <- rbind(res, tempRes)
}
res <- res[-c(1),]
### need to close j loop of results
res.j[[j]] = res

}
res.j = do.call('rbind', res.j)
file.name = paste0("SimulationResSeed", l, ".RDS")
saveRDS(res.j, file = file.name)
print(paste('Finished seed', l))
}


