###########################################################################
###==== Mosaic Monte Carlo: A new method of simulation design 
###                         to improve generalizability of findings ====###
###                Empirical Example: Screening Phase                   ###
###########################################################################
#=========================================================================#
#====================== Table of Contents ================================#
# 1. Libraries and Functions
# 2. Step 1: Set up screening phase
# 3. Step 2: Run the screening simulation
# 4. Step 3: Distinguishing systematic from nonsystematic effects 
#=========================================================================#

####================== 1. Libraries and Functions =====================####
## load relevant functions and packages
source('Effect_Size_Functions.R') # functions for running the simulation
library('parallel')

# function for running the screening simulation
do.one = function(k){
  res = do.one1(dist = cond[k,1], n = cond[k, 2], abc = cond[k, 3], est = cond[k, 4], nrep = nrep)
  res = cbind(cond[k,], res)
  colnames(res)[1:4] = colnames(cond)
  return(res)
}

####=============== 2. Step 1: Set up screening phase ================####
# levels of simulation factors used for the screening phase
cond = expand.grid(c('norm', 't', 'exp', 'elip', 'nonorm', 'mix1', 'mix2', 'mix3'), # all levels represented
                   200, # reduced levels
                   seq(0, 1, 0.5), # reduced levels
                   'ML') # reduced levels
colnames(cond) = c('dist', 'n', 'abc', 'est')

p = 9 ; m = 3 # Model size: simulation factor held fixed in screening phase (p = number of manifest variables, m = number of factors)
## For a 9-variable-3-factor model, it includes 9 factor loadings, 6 non-duplicated elements in the 3x3 factor covariance matrix and 9 error variances

# Candidate mosaic pieces: factor loadings and correlations (randomly generated inside loop of simulation)

# Decide initial values of J, K
n.mods = 100 # (J) chosen to obtain adequate sample size for multiple regression analysis in stage 3 of screening phase
nrep = 50 # largest K can computationally afford


####============ 3. Step 2: Run the screening simulation =============####
n.cores = 12
res.i = list()
for(i in 1:n.mods){
# randomly generate loadings (candidate mosaic pieces)
loadings = matrix(1, nrow = 3, ncol = p/3)
set.seed(i)
ld = runif(p-3, min = .4, max = .9)
loadings[,2:ncol(loadings)] = ld
loadings = c(loadings[1,], loadings[2,], loadings[3,])
# randomly generate factor correlations (candidate mosaic pieces)
set.seed(1000+i)
fc = runif(3, min = .1, max = .7)
fc = c(1, fc[1:2], 1, fc[3], 1)
true.theta = c(loadings, fc, rep(1, p)) # keep fixed error variance

# run the analysis in parallel
res = mclapply(1:nrow(cond), do.one, mc.cores = n.cores)
res.k = list()
for(k in 1:length(res)){
  res.k[[k]] = res[[k]][1,]
}
res.k = do.call('rbind', res.k)
res.i[[i]] = res.k
print(paste('Finished Model', i))
}

res = do.call('rbind', res.i) # this output will be used later in stage 3

# get rid of less proper versions of effect sizes originally studied in Gomer et al. (2018)
res = res[, -which(colnames(res) == "ES2_1")] ; res = res[, -which(colnames(res) == "ES2_2")] # removes less proper versions of ES2
res = res[, -which(colnames(res) == "ES3_1")] # removes less proper version of ES3 (uncorrected version)
res = res[, -which(colnames(res) == "ES4_1")] ; res = res[, -which(colnames(res) == "ES4_2")]  # removes less proper versions of ES4
res = res[, -which(colnames(res) == "ES5_1")] ; res = res[, -which(colnames(res) == "ES5_2")] # removes less proper versions of ES5
res = res[, -which(colnames(res) == "ES6_1")] # removes less proper versions of ES4

# rename columns as just ES2, etc. rather than ES2_3
colnames(res)[which(colnames(res) == "ES2_3")] = "ES2"
colnames(res)[which(colnames(res) == "ES3_2")] = "ES3"
colnames(res)[which(colnames(res) == "ES4_3")] = "ES4"
colnames(res)[which(colnames(res) == "ES5_3")] = "ES5"
colnames(res)[which(colnames(res) == "ES6_2")] = "ES6" 

# Calculate CVs - can't calculate MCSEs with this study design
CV.mat = matrix(0, nrow = 24, ncol = 8)
CV.mat = as.data.frame(SD.mat)
colnames(CV.mat) = c('dist', 'abc', paste0('ES', 1:6))
col.ind = 7:12

for(k in 1:nrow(cond)){
  temp = subset(res, dist == cond[k,1] & abc == cond[k, 3])
  if(k<9){ # i.e. conditions with model misspecification = 0
CV.mat[k,] = c(cond[k, c(1,3)], apply(temp[,col.ind], 2, sd, na.rm = T)) # calculate SD instead of CV since target close to 0
  }
  if(k>8){ # i.e. conditions with model misspecification > 0
    CV.mat[k,] = c(cond[k, c(1,3)], apply(temp[,col.ind], 2, sd, na.rm = T)/colMeans(temp[,col.ind], na.rm = T)) # calculate CV   
  }
}
CV.mat = round(CV.mat, 5)
# CVs vary depending on condition with some less than 0.1 cutoff and others greater than 0.1
# move on to step 3 of screening phase

####===== 4. Step 3: Distinguishing systematic from nonsystematic effects =====####
# get all the true parameter values from simulation (i.e. candidate mosaic pieces) to use as predictors in regression analyses
true.load = list() ; true.fc = list()
for(i in 1:n.mods){
  # randomly generate loadings
  loadings = matrix(1, nrow = 3, ncol = p/3)
  set.seed(i)
  ld = runif(p-3, min = .4, max = .9)
  loadings[,2:ncol(loadings)] = ld
  loadings = c(loadings[1,], loadings[2,], loadings[3,])
  # randomly generate factor correlations
  set.seed(1000+i)
  fc = runif(3, min = .1, max = .7)
  fc = c(1, fc[1:2], 1, fc[3], 1)
  true.load[[i]] = loadings
  true.fc[[i]] = fc
}
true.theta = list(Loadings = do.call('rbind', true.load), 
                  F.corr = do.call('rbind', true.fc))

## combine with simulation results into dataframe
out.k = list()
for(k in 1:nrow(cond)){
  temp = subset(res, dist == cond[k,1] & abc == cond[k, 3])
temp = temp[,c(3, 5, 9:14)]
out =  cbind(temp, true.theta$Loadings[,c(2:3, 5:6, 8:9)],
  true.theta$F.corr[,c(2:3, 5)])
colnames(out)[9:17] = c('f2', 'f3', 'f5', 'f6', 'f8', 'f9', 'fc.12', 'fc.13', 'fc.23')
out.k[[k]] = out
}
out.k = do.call('rbind', out.k)

# analyze systematic vs nonsystematic impacts using multiple regression
col.ind = 3:8 # effect size values
adj.r = NULL
for(i in 1:length(col.ind)){
y = out.k[,col.ind[i]]
mod = lm(y ~ f2 + f3 + f5 + f6 + f8 + f9 + fc.12 + fc.13 + fc.23, data = out.k)
adj.r[i] = summary(mod)$adj.r.squared 
}
names(adj.r) = colnames(out.k)[col.ind]
adj.r # all values less than 0.1 suggested cut-off, mosaic pieces impact results nonsystematically

