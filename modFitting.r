###########################################################################
###==== Mosaic Monte Carlo: A new method of simulation design 
###                         to improve generalizability of findings ====###
###########################################################################

# function to run regression analysis and perform various calculations
modFitting = function(dat.i, coefList){
  
  #### model fitting and comparison
  
  intercept <- c(0)
  x1 <- c(0)
  x2 <- c(0)
  x3 <- c(0)
  error_df <- data.frame(intercept, x1, x2, x3)
  coef.var = list() ; relbias = list() ; raw.coefs = list()
  
  for (i in 1:length(dat.i)){
    mod.coefs = matrix(0, ncol = 4, nrow = length(dat.i[[i]]))
    colnames(mod.coefs) = colnames(error_df)
    relbias.j = list()
    for (j in 1:length(dat.i[[i]])){
      
      regDat_df <- data.frame(dat.i[[i]][j])
      model <- lm(y ~ x1 + x2 + x3, data = regDat_df)
      summ_fit <- summary(model)
      mod.coefs[j, ] = model$coefficients
      errors <- model$coefficients - coefList[[i]]
      
      
     relbias.j[[j]] = (model$coefficients - coefList[[i]])/coefList[[i]]
      
      error_df <- rbind(error_df, errors)
      
    }
    relbias[[i]] = do.call('rbind', relbias.j)
    coef.var[[i]] = apply(mod.coefs,2,var)
    raw.coefs[[i]] = mod.coefs
  }
  error_df <- error_df[-c(1),]
  return <- list(error_df, coef.var, relbias, raw.coefs)
}

