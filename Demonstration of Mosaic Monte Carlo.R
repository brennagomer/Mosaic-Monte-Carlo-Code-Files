###########################################################################
###==== Mosaic Monte Carlo: A new method of simulation design 
###                         to improve generalizability of findings ====###
###                Demonstration of Mosaic Monte Carlo                  ###
###########################################################################
#=========================================================================#
#====================== Table of Contents ================================#
# 1. Libraries and Functions
# 2. Step 1: Set up screening phase
# 3. Step 2: Run the screening simulation
# 4. Step 3: Distinguishing systematic from nonsystematic effects 
# 5. Summarize results of simulation phase
#=========================================================================#
####================== 1. Libraries and Functions =====================####
source("MissingnessFunctions.R")
source("Convenience Functions.R")
library('norm')
library('RColorBrewer')
library('car')

# Function to generate data from regression model 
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
    dat[[k]] = cbind(y,x)
    colnames(dat[[k]]) = c('y',paste('x',1:n.pred, sep = ''))
  }
  return(dat)
}

## Find regression coefficients, F stat, R^2.adj, R^2 from mean, variance and observed variables.
mv.to.lm.coef = function(mean, covariance, n=400, y.location = 4, k = 3, deletion = FALSE){
  # Obtains multiple regression coefficients from mean and variance
  # deletion will use complete cases to get inference stats when y.hat has NA values
  # Mean and Variance are vectors/matrices including y.
  # y.location indicates the location of the y element/column (NOTE: Location must be the same for both)
  # n = nrow(dat)
  a = covariance[-y.location,-y.location] # cov(x)
  b = covariance[-y.location, y.location] #cov(x,y)
  beta.hat = solve(a)%*%b # Coefficients from the covariance matrix
  
  int =  mean[y.location] - mean[-y.location]%*%beta.hat
  coefs = c(int, beta.hat)
  names(coefs) = c("Intercept", paste('Beta.hat',1:length(beta.hat), sep = ""))
  
  #y.hat = as.matrix(cbind(1,dat[,-y.location]))%*%as.matrix(coefs, nrow = length(coefs), ncol = 1)
  SST = (n-1)*covariance[y.location, y.location]
  #R = b%*%b/(a%*%covariance[y.location, y.location])
  SSR = t(beta.hat)%*%a%*%beta.hat*(n-1)
  #SSR = sum((y.hat - mean[y.location])^2)
  R = SSR/SST
  R.adj = ((n-1)*R-k)/(n-k-1)
  Fstat = SSR/(k*covariance[y.location, y.location])/((SST-SSR)/((n-k-1)*covariance[y.location, y.location]))
  
  return(list(coefs = coefs, R.2 = R, R.adj = R.adj, Fstat = Fstat))
}

# run simulation and calculate CVs, MCSEs, and adaptively increase K
run.sim = function(K, CV.only = T, MCSE.crit = 0.1){
  # K: number of reps to use per data-generating model (i.e. can choose different values)
  
  ind = 1 # for adaptively increasing K
  while(length(ind)>0){
    res = list()
    
    # calculate performance measures for each data-generating model
    for(i in 1:60){
      
      dat = gen.reg(n = 400, coef.vec = c(0, coefs[i,]), nrep = K[i], n.pred = 3, corr = as.numeric(cors[i,]))
      misspars = readRDS(file = paste0('DemoMissParsMod', i, '.RDS'))
      
      beta3.f = NULL ; beta3.d = NULL
      for(k in 1:K[i]){
        fdat = gen.mdat(data = as.matrix(dat[[k]]), m.var = 4, misspars = as.matrix(misspars$Focused.MNAR[3:7]))
        ddat = gen.mdat(data = as.matrix(dat[[k]]), m.var = 4, misspars = as.matrix(misspars$Diffuse.MNAR[3:7]))
        
        
        # Focused MNAR
        Emt = prelim.norm(as.matrix(fdat)) # the only thing you need to specify is the dataset
        th = em.norm(s = Emt) # always keep this line the same
        resEM = getparam.norm(s = Emt, theta=th) # always keep this line the same
        
        f.res = mv.to.lm.coef(mean = resEM$mu, covariance = resEM$sigma, n = 400, y.location = 1, k = 3)
        beta3.f[k] = f.res$coefs[4]
        
        # Diffuse MNAR
        Emt = prelim.norm(as.matrix(ddat)) # the only thing you need to specify is the dataset
        th = em.norm(s = Emt) # always keep this line the same
        resEM = getparam.norm(s = Emt, theta=th) # always keep this line the same
        
        d.res = mv.to.lm.coef(mean = resEM$mu, covariance = resEM$sigma, n = 400, y.location = 1, k = 3)
        beta3.d[k] = d.res$coefs[4]
      }
      beta3.f = (beta3.f - coefs[i,3])/coefs[i,3]
      beta3.d = (beta3.d - coefs[i, 3])/coefs[i,3]
      
      res[[i]] = data.frame('Focused' = beta3.f, 'Diffuse' = beta3.d)
    }
    
    # calculate MCSEs on each performance measure across 60 data-generating models
    MCSE = matrix(0, ncol = 2, nrow = 60)
    for(i in 1:60){
      MCSE[i,] = apply(res[[i]], 2, sd)/sqrt(K[i])
    }
    
    # calculate relative bias and combine with MCSE information
    overall = data.frame('Model' = paste(1:60), do.call('rbind', lapply(res, colMeans)))
    overall.MCSE = data.frame(overall[,1:2], MCSE[,1], overall[,3], MCSE[,2])
    
    # adaptively increase K for data-generating models whose MCSEs don't yet meet screening threshold
    ind = which(overall.MCSE[,3]>MCSE.crit|overall.MCSE[,5]>MCSE.crit)
    K[ind] = K[ind] + 100
    print(K[ind][1])
  }
  
  # recalculate CV 
  CV.foc = sd(overall$Focused)/mean(overall$Focused)
  CV.dif = sd(overall$Diffuse)/mean(overall$Diffuse)
  CV.res = c(60, CV.foc, CV.dif)
  
  # choose what output to provide
  if(CV.only){
    out = CV.res
  }
  if(!CV.only){
    out = list(CV = CV.res, K = K, overall.MCSE = overall.MCSE)
  }
  return(out)
}

####================== 2. Step 1: Set up screening phase =====================####
# candidate mosaic pieces: correlations and regression coefficients
set.seed(1)
coefs = runif(n = 3*60, min = -5, max = 5)
coefs = matrix(coefs, nrow = 60, ncol = 3, byrow = T)
set.seed(2)
cors = runif(n = 3*60, min = -.6, max = .6)
cors = matrix(cors, nrow = 60, ncol = 3, byrow = T)


# get missingness parameters for a logistic model of missingness corresponding to each data-generating model
for(i in 1:60){
  dat = gen.reg(n = 10000, coef.vec = c(0, coefs[i,]), nrep = 1, n.pred = 3, corr = as.numeric(cors[i,]))
  misspars = getmisspars_adaptive(data = as.matrix(dat[[1]]), sign = 1, miss.col = 4, abs.miss = .1, n.var = 4, mechanisms = c('Focused MNAR', 'Diffuse MNAR'))
  saveRDS(misspars, file = paste0('DemoMissParsMod', i, '.RDS'))
}

####================== 3. Step 2: Run the screening simulation =====================####

### formal screening criteria
# calculate CV: do coefs/cors affect bias?
temp = run.sim(rep(10, 60), CV.only = F, MCSE.crit = .2)

temp$CV # CV greater than 0.1 cutoff
# results impacted by candidate mosaic pieces. Proceed to step 3 of screening phase.


####================== 4. Step 3: Distinguishing systematic from nonsystematic effects =====================####
comp.table = cbind(out$overall.MCSE[,c(1,2,4)], coefs, cors)
colnames(comp.table)[3:9] = c('Diffuse', 'beta1', 'beta2', 'beta3', 'cor.12', 'cor.13', 'cor.23')

# regression
out.d = lm(Diffuse~beta1 + beta2 + beta3 + cor.12 + cor.13 + cor.23, data = comp.table)
summary(out.d)
vif(out.d)

out.f = lm(Focused~beta1 + beta2 + beta3 + cor.12 + cor.13 + cor.23, data = comp.table)
summary(out.f)
vif(out.f)

reg.res = cbind(c(summary(out.d)$coef[,1],
                  summary(out.d)$adj.r.squared,
                  summary(out.d)$fstatistic[1]),
                c(summary(out.f)$coef[,1],
                  summary(out.f)$adj.r.squared,
                  summary(out.f)$fstatistic[1]))
colnames(reg.res) = c('Diffuse', 'Focused')
nice_table(reg.res[,c(2,1)]) # mosaic pieces impact results nonsystematically.

# check MCSEs to increase K according to simulation threshold
temp = run.sim(rep(10, 60), CV.only = F, MCSE.crit = .1)


####================== 5. Summarize results of simulation phase =====================####
# can use output from line 189 as simulation results.

# Combine results
comp.table = cbind(temp$overall.MCSE[,c(1,2,4)], coefs, cors)
colnames(comp.table)[3:9] = c('Diffuse', 'beta1', 'beta2', 'beta3', 'cor.12', 'cor.13', 'cor.23')

#----------------------------------------------------------------------------------------#
### Does diffuse MNAR lead to more biased regression coefficient estimates compared to focused MNAR?    

# Cohen's d as overall summary
cohen.d = (mean(comp.table$Focused) - mean(comp.table$Diffuse))/(sqrt((59*var(comp.table$Focused) + 59*var(comp.table$Diffuse))/(118)))

# Distributional summary of bias using boxplots
bias.df = temp$overall.MCSE[,c(2, 4)]
colnames(bias.df) = c('Focused', 'Diffuse')

save.plot = 'Biasboxplot.pdf'
pdf(save.plot, width=4, height=6)
par(mar=c(5.1, 5.1, 3.1, 3.1), xpd=FALSE)
boxplot(bias.df, ylim = c(-1,1), ylab = 'Relative Bias', 
        cex.lab = 2, cex.main = 2, cex.axis = 2)
abline(h=0)
abline(h = .1, lty = 2)
abline(h = -.1, lty = 2)
dev.off()

#----------------------------------------------------------------------------------------#
### How often does diffuse MNAR lead to more biased regression coefficient estimates?    

# calculate proportion
ind = abs(comp.table$Diffuse)>abs(comp.table$Focused)
prop.d = mean(ind)

# calculate Cohen's h
cohen.h = 2*(asin(sqrt(prop.d)) - asin(sqrt(1-prop.d)))
cohen.d ; prop.d ; cohen.h


