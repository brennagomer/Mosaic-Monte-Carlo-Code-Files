###########################################################################
###==== Mosaic Monte Carlo: A new method of simulation design 
###                         to improve generalizability of findings ====###
###                Empirical Example: Analyze Results                   ###
###########################################################################
#=========================================================================#
#====================== Table of Contents ================================#
# 1. Libraries and Functions
# 2. Read in results
# 3. Recreate Table  4 (hierarchical regression)
# 4. Recreate Table  5 (distance to F0 for 3 effect size measures)
#=========================================================================#
####=============== 1. Libraries and Functions ========================####
library(xtable) ; library(matrixcalc) 
source("Convenience Functions.R") 

####================== 2. Read in Results =============================####

res = readRDS('ES_resultsAll.RDS')

#---------------------------------------------------------------------#

# get rid of less proper versions of effect sizes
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
res$dist = factor(res$dist,levels(res$dist)[c(7,8,2,1,6,3:5,9)])
levels(res$dist) = c("Normal", "t", "Exponential", "Elliptical", "Non-normal", "Mix 1", "Mix 2", "Mix 3")

####============ 3. Recreate Table  4 (hierarchical regression) ===============####
## create a list of linear models for each effect size with the full and reduced model summaries ##
ESnames = colnames(res[,which(colnames(res) == "ES1"):which(colnames(res)=="nES5_2")]) # names of all effect sizes from ES1 to nES5_2
ESmods = list()
for(i in 1:length(ESnames)){
  ind = which(is.finite(res[, ESnames[i]]))
  res.sub = res[ind,]
  full = summary(lm(res.sub[,which(colnames(res.sub) == ESnames[i])] ~ p + dist + n + abc + est, data = res.sub))
  reduced = summary(lm(res.sub[,which(colnames(res.sub) == ESnames[i])] ~ abc, data = res.sub)) 
  ESmods[[i]] = list(full, reduced)
  names(ESmods[[i]]) = c("full", "reduced")
}
names(ESmods) = ESnames

## create a dataframe of just R^2_adj. ####
adj.r.df = as.data.frame(matrix(0, nrow = length(ESnames), ncol = 2))
for(i in 1:length(ESnames)){
  adj.r.df[i,] = cbind(ESmods[[i]]$full$adj.r.squared, ESmods[[i]]$reduced$adj.r.squared)
}
adj.r.df = cbind(adj.r.df, adj.r.df[,1] - adj.r.df[,2]) # adds a column for change in r^2_adj (full - reduced)
colnames(adj.r.df) = c("full adj.r", "reduced adj.r", "change adj.r")
rownames(adj.r.df) = ESnames
xtable(adj.r.df, digits = 4)

####========= 4. Recreate Table  5 (distance to F0 for 3 effect size measures) =======####
## Subsetting #
# Distance from F_0 matrix (raw)
distmat = cbind(res[, 1:which(colnames(res) == "est")], res[,(which(colnames(res) == "fmlo_hat")):(which(colnames(res) == "nES5_2"))] - res$fmlo)
#subsetted distance matrix, absolute value distance averaged over misspecification size
abs.dist = abs(distmat[, which(colnames(distmat) == "fmlo_hat"):length(distmat)])
abs.dist = data.frame(distmat[,c(1, 3:6)], abs.dist)
# subsetted over abc
distabc = aggregate(.~p + dist + n + est, abs.dist, mean, na.rm = T)[,-5] # mean abs distance across abc, remove abc column
# subsetted over n afterwards
dist.abcn = aggregate(.~ est+dist+p, distabc, mean, na.rm = T)[,-4] # mean abs distance across n, remove n column

colSums(dist.abcn[,10:15]) # ES3 is closest followed by ES6 followed by ES2, 
# although we will present for ES1 to be consistent with original article

#---------------------------------------------------------------------#
##### Best 3 ES Distance from F_0
F_0.table = data.frame(dist.abcn[,1:3], dist.abcn$ES1, dist.abcn$ES3, dist.abcn$ES6)
names(F_0.table)[4:6] = c('ES1', "ES3", "ES6")
temp = subset(F_0.table, est == "ML")
temp1 = subset(F_0.table, est == "M-est")[,4:6]
temp = data.frame(temp[,3], temp[,2], temp[,4], temp1[,1], temp[,5], temp1[,2], temp[,6], temp1[,3])
colnames(temp) = c("p", "Distribution", "ML1", "M1", "ML3", "M3", "ML6", "M6") 
F_0.table = temp
print(xtable(F_0.table, digits = 4), include.rownames = FALSE)


