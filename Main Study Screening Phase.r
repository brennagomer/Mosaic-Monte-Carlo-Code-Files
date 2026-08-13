###########################################################################
###==== Mosaic Monte Carlo: A new method of simulation design 
###                         to improve generalizability of findings ====###
###                Main Study: Screening phase                          ###
###########################################################################
#=========================================================================#
#====================== Table of Contents ================================#
# 1. Libraries and Functions
# 2. Step 1: Set-up screening phase
# 3. Step 2: Run the screening simulation
# 4. Step 3: Distinguish systematic vs nonsystematic effects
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
  
  bias.ind = 1
 while(length(bias.ind)>0){
  ### generate data: Correlated x's ###
  popDat <- genDatPopMod(n, n.var, y.col, seed1, number.unique.mods, 
                         nrep, min.corr, max.corr, var.e, var.window, regCoefMin, regCoefMax)
  dat.i = popDat[[1]]
  
  ### population parameters ###
  true.coefs = do.call('rbind', popDat[[2]])
    colnames(true.coefs) = paste0('beta', 0:3)
  
    true.cors = do.call('rbind', popDat[[3]])
    colnames(true.cors) = c('r12', 'r13', 'r23')
    true.vals = cbind(true.coefs, true.cors)
   
    ### Run regression analysis ###
    var.betas = list()
  for(m in 1:number.unique.mods){
  x.mat = cbind(1, dat.i[[m]][[1]][,-1]) # get x columns
  true.cov.beta = var.e*solve(t(x.mat)%*%x.mat) # cov(beta) = error.var*(XtX)^-1
  var.betas[[m]] = diag(true.cov.beta)
  }
  var.betas = do.call('rbind', var.betas)
  var.betas = data.frame(n, number.unique.mods, 1:number.unique.mods,'True', var.betas)  
      colnames(var.betas) = c("Sample.Size", "Number.Mods", 'Model', 'Value', paste0('Beta', 0:3))

  coefList = popDat[[2]] # population coefficients
  
  fitMod <- modFitting(dat.i, coefList)
  
  ### calculate MCSEs ###
  B = 200 # number of bootstrap replications for the MCSE of variance
  MCSE.bias = matrix(0, nrow = number.unique.mods, ncol = 4)
  MCSE.var = matrix(0, nrow = number.unique.mods, ncol = 4)
  if(number.unique.mods<1000){ # i.e. more than 1 replication to calculate MCSEs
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
  if(number.unique.mods==1000){ # MCSEs cannot be calculated in this condition (i.e. 1 replication per data-generating model)
    MCSE.bias[i,] = rep(NA, 4)
    MCSE.var[i,] = rep(NA, 4)
    colnames(MCSE.bias) = colnames(MCSE.var) = colnames(fitMod[[4]][[1]])
  }
  
  # check if have enough precision at current K
  bias.ind = which(apply(MCSE.bias>.2, 1, any))
  
  # screening threshold for MCSEs
  var.bench = var.betas[,5:8]*.2
  var.ind = apply(MCSE.var > var.bench, 1, any)
  
  # increase K for models whose MCSEs don't meet the desired threshold
  nrep[bias.ind] = nrep[bias.ind] + 100
  print(nrep[bias.ind][1])
 }
 
  ### SD Bias (instead of CV since target close to 0) ###
  agg.bias = do.call('rbind', lapply(fitMod[[3]], colMeans))
  sd.bias = apply(agg.bias, 2, sd)

  ### Variance ###
  coef.var <- fitMod[[2]]
  coef.var = do.call('rbind',coef.var) # reorganize
  est.var = data.frame(n, number.unique.mods, 1:number.unique.mods,'Empirical', coef.var)  
  colnames(est.var) = c("Sample.Size", "Number.Mods", 'Model', 'Value', paste0('Beta', 0:3))
  
  # Calculate CVs and ratio of empirical to true variance
  cv.var.ratio = NULL ; var.ratio = list()
  for(i in 5:8){
  var.ratio[[i]] = (est.var[,i]/var.betas[,i])
  cv.var.ratio[i] = sd(var.ratio[[i]])/mean(var.ratio[[i]])
  }
 var.ratio = var.ratio[5:8]
  cv.var.ratio = cv.var.ratio[5:8]
  names(cv.var.ratio) = paste0('beta', 0:3)
  
  ### Get output ###
  names(sd.bias) = names(cv.var.ratio)
  out = list(true.var.betas = var.betas, MCSE.bias = MCSE.bias, MCSE.var = MCSE.var, var.ratio = var.ratio, Agg.bias = agg.bias, 
             Res = data.frame(Type = c('SDbias', 'CVvarRatio'), rbind(sd.bias, cv.var.ratio)),
             True = true.vals)
  
  return(out)
}

####================== 2. Step 1: Set-up screening phase ===================####
# J and K values
simComb <- matrix(
  c(50, 200), # J = 50 chosen to obtain adequate sample size for step 3 multiple regression analyses
  ncol = 2,
  byrow = TRUE
)

colnames(simComb) <- c("number.unique.mods", "nrep")

# constant conditions
n.var = 4 ; y.col = 1

# simulation factors with reduced levels for screening phase
n = 50 ; var.e = 100 

# boundaries for candidate mosaic pieces
min.corr = .1 ; max.corr = .6 # correlation is fixed now
regCoefMin <- 0.25 ; regCoefMax <- 10 

####================= 3. Step 2: Run the screening simulation ==================####
  seed1 = 1
  tempRes = do.one(simComb[1,])
  
  # reformat results
  res = data.frame(n = n, var = var.e, tempRes$Res)
  
  var.ratio = do.call('cbind', tempRes$var.ratio)
  colnames(var.ratio) = paste0('beta', 0:3)
  
  agg.bias = tempRes$Agg.bias
  
####========== 4. Step 3: Distinguish systematic vs nonsystematic effects =======####  
  # use multiple regression with candidate mosaic pieces as predictors
  adjR = matrix(0, ncol = 3, nrow =4)
  colnames(adjR) = c('Coef', 'Bias', 'Var Ratio')
  adjR = as.data.frame(adjR)
for(i in 1:ncol(agg.bias)){
 mod = lm(agg.bias[,i] ~ beta0 + beta1 + beta2 + beta3 + r12 + r13 + r23, data = as.data.frame(tempRes$True))
adjR[i,1] = colnames(var.ratio)[i]
  adjR[i,2] = summary(mod)$adj.r.squared
  mod = lm(var.ratio[,i] ~ beta0 + beta1 + beta2 + beta3 + r12 + r13 + r23, data = as.data.frame(tempRes$True))
  adjR[i,3] = summary(mod)$adj.r.squared
}

out = cbind(adjR[,1], t(res[1,4:7]), t(res[2,4:7]), adjR[,2:3])
# R^2_adj. values are below suggested threshold, mosaic pieces impact results nonsystematically.

               