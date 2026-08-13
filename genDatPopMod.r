###########################################################################
###==== Mosaic Monte Carlo: A new method of simulation design 
###                         to improve generalizability of findings ====###
###########################################################################

# function to create a list of datasets from several data-generating regression models

genDatPopMod = function(n, n.var, y.col, seed1, number.unique.mods, nrep, min.corr, max.corr, var.e, regCoefMin, regCoefMax){
  
  # set seeds for replicability
  set.seed(seed1)
  seed.mat = matrix(sample(1:3000, size = number.unique.mods*3, replace = F), 
                    ncol = 3, nrow = number.unique.mods)

  dat.i = list() ; coefList = list() ; corrList = list() ; sig.i = list()
  
  for (i in 1:number.unique.mods){
    # create dataset from a set of population parameters
    set.seed(seed.mat[i,1])
    coefList[[i]] = runif(n.var, regCoefMin, regCoefMax)
    set.seed(seed.mat[i,2])
    corrList[[i]] = runif(n = (n.var-1)*(n.var-2)/2, min = min.corr, max = max.corr)
    
    dat.i[[i]] = gen.reg(n = n, coef.vec = as.matrix(coefList[[i]]), seed = seed.mat[i,3], 
                         nrep = nrep[i], n.pred = n.var-1, corr = corrList[[i]], error.var = var.e)
    
    # True parameter values for this population model
    sig = diag(n.var-1) ; sig[lower.tri(sig)] = corrList[[i]]
    sig[upper.tri(sig)] <- t(sig)[upper.tri(t(sig))]
    sig.i[[i]] = sig
  }
  
  return <- list(dat.i, coefList, corrList, sig.i)
}
