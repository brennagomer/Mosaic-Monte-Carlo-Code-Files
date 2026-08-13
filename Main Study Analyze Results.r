###########################################################################
###==== Mosaic Monte Carlo: A new method of simulation design 
###                         to improve generalizability of findings ====###
###                Main Study: Analyze results                          ###
###########################################################################
#=========================================================================#
#========================= Table of Contents =============================#
# 1. Libraries and Functions 
# 2. Bias Results
# 3. Variance Results
# 4. MCSE Results
#=========================================================================#
####=============== 1. Libraries and Functions ========================####
library(xtable) ; library(RColorBrewer) ; library(ggsci)

source("Convenience Functions.R") 

####======================= 2. Bias Results =========================####

######### Average bias of beta1.hat across all 500 test runs #########
# this will help disentangle the amount of bias that comes from the number of unique mods vs. differences in random seeds
out = list()
for(k in 1:500){
file.name = paste0("SimulationResSeed", k, ".RDS")
res = readRDS(file = file.name)

bias_res <- subset(res, Eval.Crit == "Bias")
val.col = 9 ; cond.cols = c(2,1) ; col.crit = 3
out[[k]] = raw_table(res = bias_res, val.col = val.col, cond.cols = cond.cols, col.crit = col.crit, nice = F) 
out[[k]] = out[[k]][order(as.numeric(out[[k]]$Sample.Size)),]
}
out = do.call('rbind', out)
out = out[order(as.numeric(out$Sample.Size)),]
samp.sizes = unique(out$Sample.Size)
out$Sample.Size = as.numeric(out$Sample.Size)
var.conds = unique(out$Error.Var)
out$Error.Var = as.numeric(out$Error.Var)

biasb1.500tests.j = list() ; biasb1.max.j= list() 
for(j in 1:length(var.conds)){
  temp = list() ; temp.max = list()
for(i in 1:length(samp.sizes)){
  
  box = subset(out, Sample.Size==samp.sizes[i] & Error.Var == var.conds[j])
  save.plot = paste0('Biasb3n', samp.sizes[i], 'var', var.conds[j], '.pdf')
  pdf(save.plot, width=14, height=8)
  par(mar=c(6.1, 6.1, 3.1, 3.1))
  boxplot(box[,3:10], ylab = 'Relative Bias', xlab = 'Ratio of Population Models to Replications', xaxt = 'n',
          cex.lab = 3, cex.axis = 2, cex = 3)
  axis(side = 1, at = 1:8, labels = c("1/1000", '10/100', '20/50', '25/40', '40/25', '50/20', '100/10', '1000/1'),
       cex.axis = 2, cex.lab = 3)
  abline(h = 0, lwd = 3)
  abline(h = .025, lty = 3, lwd = 3) ; abline(h = -.025, lty = 3, lwd = 3)
  abline(h = .01, lty = 2, lwd = 3) ; abline(h = -.01, lty = 2, lwd = 3)
  dev.off()
  temp[[i]] = colMeans(abs(subset(out, Sample.Size==samp.sizes[i] & Error.Var == var.conds[j])))
temp.max[[i]] = apply(subset(abs(out), Sample.Size==samp.sizes[i] & Error.Var == var.conds[j]), 2, max)
}
  biasb1.500tests.j[[j]] = do.call('rbind', temp)
  biasb1.max.j[[j]] = do.call('rbind', temp.max)
}  

biasb1.500tests = as.data.frame(do.call('rbind', biasb1.500tests.j))

biasb1.500tests = biasb1.10tests[order(as.numeric(biasb1.500tests$Sample.Size)),]
  biasb1.500tests$Sample.Size = as.character(biasb1.500tests$Sample.Size)
  biasb1.500tests$Error.Var = as.character(biasb1.500tests$Error.Var)
print(xtable(biasb1.500tests, digits = 4), include.rownames = F)

# max bias
biasb1.max = as.data.frame(do.call('rbind', biasb1.max.j))

biasb1.max = biasb1.max[order(as.numeric(biasb1.max$Sample.Size)),]
biasb1.max$Sample.Size = as.character(biasb1.max$Sample.Size)
biasb1.max$Error.Var = as.character(biasb1.max$Error.Var)
print(xtable(biasb1.max, digits = 4), include.rownames = F)

####=================== 3. Variance Results ========================####
# simulation factors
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

sampleSize = c(50, 75, 100, 200, 400) ; var.conds = c(9, 25, 100)

# get results
var.res.mk = list()
for(k in 1:nrow(simComb)){
  number.unique.mods = simComb[k, 1] ; var.res.m = list()
for(m in 1:length(var.conds)){
  var.e = var.conds[m] ; var.res = list()
var.res = list()
for(i in 1:length(sampleSize)){
n = sampleSize[i]   ; var.res.l = list()
for(l in 1:500){
file.name = paste0('VarBetasErrorVar', var.e, 'SampSize', n, 'NumberMods', number.unique.mods, 'Seed', l, '.RDS')
var.res.l[[l]] = readRDS(file.name)
}
var.res.l = do.call('rbind', var.res.l)

temp = subset(var.res.l, Value == 'True')
temp1 = subset(var.res.l, Value == 'Empirical')
temp = todf(c(temp[1, 1:3, ],colMeans(temp[,6:9])))
temp = cbind(temp[,1:3], 'True', temp[, 4:7])
colnames(temp)[4] = 'Value'

temp1 = todf(c(temp1[1, 1:3, ],colMeans(temp1[,6:9])))
temp1 = cbind(temp1[,1:3], 'Empirical', temp1[, 4:7])
colnames(temp1)[4] = 'Value'
var.res[[i]] = rbind(temp, temp1)
}
    
var.res.m[[m]] = do.call('rbind', var.res)
  
  }
 var.res.mk[[k]] =  do.call('rbind', var.res.m)
}

var.res = do.call('rbind', var.res.mk)

val.col = 8 ; cond.cols = c(2, 1, 4) ; col.crit = 3
temp = raw_table(res = var.res, val.col = val.col, cond.cols = cond.cols, col.crit = col.crit, nice = F) 

temp = temp[order(temp$Sample.Size),]
temp = temp[,-11]
temp$Sample.Size = as.character(temp$Sample.Size)
temp$Error.Var = as.character(temp$Error.Var)
print(xtable(temp, digits = 4), include.rownames = FALSE)

## ratio of true to empirical variances
ratios = subset(temp, Value=='Empirical')[,4:10]/subset(temp, Value=='True')[,4:10]

new.tab = cbind(subset(temp, Value=='Empirical')[,1:2], ratios)
print(xtable(new.tab, digits = 4), include.rownames = FALSE)
# look at differences in values:
diffs = subset(temp, Value == 'True')[,4:10] - subset(temp, Value == 'Empirical')[,4:10]

diffs = cbind(subset(temp, Value == 'True')[,1:2], diffs)
print(xtable(diffs, digits = 4), include.rownames = FALSE)

####======================== 4. MCSE Results ==========================####

out = list()
for(k in 1:500){
  file.name = paste0("SimulationResSeed", k, ".RDS")
  res = readRDS(file = file.name)
  
  MCSE_res <- subset(res, Eval.Crit == "MCSE.var.max")
  val.col = 8 ; cond.cols = c(2,1) ; col.crit = 3
  out[[k]] = raw_table(res = MCSE_res, val.col = val.col, cond.cols = cond.cols, col.crit = col.crit, nice = F) 
  out[[k]] = out[[k]][order(as.numeric(out[[k]]$Sample.Size)),]
}
out = do.call('rbind', out)
out = out[order(as.numeric(out$Sample.Size)),]
samp.sizes = unique(out$Sample.Size)
out$Sample.Size = as.numeric(out$Sample.Size)
var.conds = unique(out$Error.Var)
out$Error.Var = as.numeric(out$Error.Var)
out = out[,-10]

MCSE.out = list() ; MCSE.max.j= list() 
for(j in 1:length(var.conds)){
  temp = list() ; temp.max = list()
  for(i in 1:length(samp.sizes)){
    
    box = subset(out, Sample.Size==samp.sizes[i] & Error.Var == var.conds[j])
    save.plot = paste0('MCSEBiasb0n', samp.sizes[i], 'var', var.conds[j], '.pdf')
    pdf(save.plot, width=14, height=8)
    par(mar=c(6.1, 6.1, 3.1, 3.1))
    boxplot(box[,3:9], ylab = 'MCSE', xlab = 'Ratio of Population Models to Replications', xaxt = 'n',
            cex.lab = 3, cex.axis = 2, cex = 3)
    axis(side = 1, at = 1:7, labels = c("1/1000", '10/100', '20/50', '25/40', '40/25', '50/20', '100/10'),
         cex.axis = 2, cex.lab = 3)
    abline(h = 0, lwd = 3)
    abline(h = .025, lty = 3, lwd = 3) 
    abline(h = .01, lty = 2, lwd = 3) 
    dev.off()
    temp[[i]] = colMeans(abs(subset(out, Sample.Size==samp.sizes[i] & Error.Var == var.conds[j])))
    temp.max[[i]] = apply(subset(abs(out), Sample.Size==samp.sizes[i] & Error.Var == var.conds[j]), 2, max)
  }
  MCSE.out[[j]] = do.call('rbind', temp)
  MCSE.max.j[[j]] = do.call('rbind', temp.max)
}  

MCSE.out = as.data.frame(do.call('rbind', MCSE.out))

MCSE.out = MCSE.out[order(as.numeric(MCSE.out$Sample.Size)),]
MCSE.out$Sample.Size = as.character(MCSE.out$Sample.Size)
MCSE.out$Error.Var = as.character(MCSE.out$Error.Var)
print(xtable(MCSE.out, digits = 4), include.rownames = F)

# max bias
MCSE.max = as.data.frame(do.call('rbind', MCSE.max.j))

MCSE.max = MCSE.max[order(as.numeric(MCSE.max$Sample.Size)),]
MCSE.max$Sample.Size = as.character(MCSE.max$Sample.Size)
MCSE.max$Error.Var = as.character(MCSE.max$Error.Var)
print(xtable(MCSE.max, digits = 4), include.rownames = F)

