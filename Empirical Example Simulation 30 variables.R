###########################################################################
###==== Mosaic Monte Carlo: A new method of simulation design 
###                         to improve generalizability of findings ====###
###                Empirical Example: Simulation Phase                  ###
###########################################################################
#=========================================================================#
#====================== Table of Contents ================================#
# 1. Libraries and Functions
# 2. Set up simulation conditions for simulation phase
# 3. Stage 2: Run the screening simulation
# 4. Stage 3: Distinguishing systematic from nonsystematic effects 
#=========================================================================#
## Model size
p = 30 # number of manifest variables
m = 3 # number of factors
####================== 1. Libraries and Functions =====================####
## load relevant functions and packages
source('Effect_Size_Functions.R')
library('parallel')

# function for running simulation
do.one = function(k){
  res = do.one1(dist = cond[k,1], n = cond[k, 2], abc = cond[k, 3], est = cond[k, 4], nrep = nrep)
  res = cbind(cond[k,], res)
  colnames(res)[1:4] = colnames(cond)
  return(res)
}

####============ 2. Set up simulation conditions for simulation phase ================####
# Mosaic pieces: factor loadings and correlations (randomly generated inside loop of simulation)

# Decide values of J, K
n.mods = 100 # largest J can computationally afford
nrep = 50 # largest K can computationally afford

# Full set of simulation factors
cond = expand.grid(c('norm', 't', 'exp', 'elip', 'nonorm', 'mix1', 'mix2', 'mix3'),
            c(75, 100, 120, 150, 200, 300, 500, 800, 1000),
            seq(0, 1, 0.1),
            c('ML', 'M-est'))
colnames(cond) = c('dist', 'n', 'abc', 'est')

####======================= 3. Run simulation phase =============================####
n.cores = 16

# Run full simulation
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
true.theta = c(loadings, fc, rep(1, p)) # leave error variance alone

res = mclapply(1:nrow(cond), do.one, mc.cores = n.cores)

saveRDS(res, paste0('ES_results', p, 'Mod', i, '.RDS'))
}

