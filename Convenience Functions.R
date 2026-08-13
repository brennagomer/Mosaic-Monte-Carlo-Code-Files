############################################
###====  Convenient Functions   ====###
############################################
# This code includes general all-purpose functions
# that are useful for summarizing results
#==========================================#
# last modified by Brenna, April 2, 2021
# created file
#==========================================#
#============ Table of Contents ============#
# 1. Libraries and Functions
#===========================================#

####===== 1. Libraries and Functions =====####
### Libraries ###
library(xtable)
library(stringr)
####===== 2. Dataframe Functions =====####

# Convert a df from wide to long format for one variable criteria
wide_to_long = function(temp, colstorow.var,cond.cols, newvar.col){
  # temp = data, colstorow.var = part of col.name want to be value of a new variabele (i.e. MI.b1 becomes MI value of Method)
  # cond.cols = conditions that should stay constant
  # colstorow.var = part of colnames or column numbers of columns want turn into rows
  # newvar.col = name of new variable (i.e. Method) if colstorow.var is colname
  #             OR name of column containing old colnames, name of new column variable 
  # colstorow.ind = 'index' column numbers of columns turn into rows
  if(is.character(colstorow.var)){
  ind = grep(colstorow.var[1], colnames(temp))
  
  new.colnames = colnames(cbind(colstorow.var[1], as.data.frame(temp[,c(cond.cols,ind)])))
  new.colnames =  str_replace_all(new.colnames,"_" , "") 
  new.colnames = str_replace_all(new.colnames,colstorow.var[1] , "")
  new.colnames[1] = newvar.col
  new.colnames = gsub('.', '', x = new.colnames, fixed = T)
  combine = list()
  for (j in 1:length(colstorow.var)){
    ind = grep(colstorow.var[j], colnames(temp)) ##finds columns with particular method
    combine[[j]] = cbind(colstorow.var[j], as.data.frame(temp[,c(cond.cols,ind)])) ##combines method, first 7 columns of temp, and the columns with the method
    ##renames columns so that they can be generalize 
    colnames(combine[[j]])<-new.colnames
  }
  colnames(combine[[j]])
}
if(is.numeric(colstorow.var)){
  ind = colstorow.var
combine = list()
for(j in 1:length(ind)){
 combine[[j]] = named_df(df.parts = list(temp[,-ind],  colnames(temp)[ind[j]], temp[,ind[j]]), 
          new.colnames = list(colnames(temp[,-ind]), newvar.col[1], newvar.col[2]))
}
 }
  return(do.call('rbind',combine))
}

# Convert dataframe in long format to wide format
long_to_wide = function(temp, cond.cols, rowtocol, coltorow, coltorow.name, new.colnames){
  # temp = dataframe, cond.cols = condition columns to keep in long format
  # rowtocol = which column has row values want to switch to columns
  # coltorow = which column has values corresponding to rowtocol want to convert to row
  # coltorow.name = new column name for coltorow values
  # new.colnames = new column names for rowtocol variables
  temp.j = list()
  for(j in 1:length(new.colnames)){
    new.temp = temp[temp[,rowtocol]==new.colnames[j],]
    temp.j[[j]] =  new.temp
  }
  test =  do.call('rbind', lapply(temp.j , function(i) i[,cond.cols]))
  test = unlist(apply(test,2,unique))==unlist(apply(temp[,cond.cols],2,unique))
  if(!all(test)){print('WARNING: Condition columns not all the same for rowtocol variable. Please revise input dataframe.')}
  temp.j = do.call('cbind', lapply(temp.j , function(i) i[,coltorow])) 
  colnames(temp.j) = new.colnames
  
  res.out = named_df(df.parts = list(new.temp[,cond.cols], colnames(temp)[coltorow], temp.j),
                    new.colnames = list(colnames(new.temp)[cond.cols], coltorow.name, colnames(temp.j)))
  return(res.out)
}

# Remove columns of a dataframe don't need anymore
rm_dfcols = function(data, rm.colnames){
  rm.cols = unlist(lapply(rm.colnames, grep, colnames(data)))
  return(data[,-rm.cols])
}

todf = function(res){
  # transforms a vector into a dataframe
  if(is.null(names(res))==FALSE){
    res.names = names(res)
  } else{
    res.names = paste("V", 1:length(res), sep = "")
  }
  res = as.numeric(as.character(res))
  res = as.data.frame(t(as.matrix(res)))
  colnames(res) = res.names
  return(res)
}

# Internal function for miceMNAR approach
multi_grepcols = function(col.names, df){
  return(sapply(col.names, function(i) grep(i, colnames(df))))
}

# converts to NA values for a single vector
code.toNA = function(data, oldval){
  na.ind =  which(data == oldval)
  data[na.ind] = NA
  return(data)
}

# Get dataframe with specified colnames in 1 step
named_df = function(df.parts, new.colnames){
  # df.parts = list of pieces to go in dataframe
  # new.colnames = list of colnames for dataframe (corresponding to df.parts and must be same length list)
  keep.ind = !unlist(lapply(new.colnames, is.null))
  df.parts = as.data.frame(df.parts)
  colnames(df.parts) = unlist(new.colnames[keep.ind])
  return(df.parts)
}

# Recombine results so that a list originally as list[[i]][[j]] becomes list[[j]][[i]]
list_ij_to_ji = function(res, collapse = F){
  l.names = names(res[[1]])
  if(is.null(l.names)){
  l.names = paste('TempListName', 1:length(res[[1]]), sep = '')
  }
  res.j = list()
  for(j in 1:length(l.names)){
    res.j[[j]] = lapply(res, function(i)i[[j]])
  }
  names(res.j) = l.names
  if(collapse){
    res.j = lapply(res.j, function(i) do.call('rbind', i))
  }
  return(res.j)
}

keep_ind = function(old.list){
  return(!unlist(lapply(old.list, is.null)))
}

####===== 3. Table Functions =====####

# Make table of raw results output
raw_table = function(res, val.col, cond.cols, col.crit, nice = T, digits = 4, check.cond.cols = F){
 # res: results; val.col: column want summarized in a table; 
  #     cond.cols: conditions included in rows of table
  #     col.crit: column of res that want to use as criteria to summarize val.col
  #     nice: T/F use nice_table function for latex?
  newcols = unique(res[,col.crit])
  new.df = subset(res, res[,col.crit] == newcols[1])[, cond.cols]
  if(length(cond.cols)==1){
  new.df = as.matrix(new.df)
  }
  newvals = matrix(0, nrow = nrow(new.df), ncol = length(newcols))
  check.cols = list()
  for(i in 1:length(newcols)){
    if(check.cond.cols){
    check.cols[[i]] = subset(res, res[,col.crit] == newcols[i])[,cond.cols]
    }
    newvals[,i] = as.numeric(subset(res, res[,col.crit] == newcols[i])[, val.col])
  }
  out = as.data.frame(matrix(0, ncol = ncol(new.df) + ncol(newvals), nrow = nrow(newvals)))
  out[,1:ncol(new.df)] = new.df
  out[,(ncol(new.df)+1):ncol(out)] = newvals
  colnames(out) = c(colnames(res)[cond.cols], newcols)
 # colnames(newvals) = newcols
 # new.df = as.data.frame(cbind(new.df, newvals))
 # out = new.df
  if(check.cond.cols){
    out = list(Table = new.df, CheckConds = check.cols)
  }
    if(nice){
      #out = nice_table(new.df, digits = digits)
      return(nice_table(out, digits = digits))
    } 
  return(out)
}

# turn results into a nice LaTeX table
nice_table = function(res, digits = 4, caption = NULL, label = NULL){
  return(print(xtable(res, digits = digits, caption = caption, label = label), include.rownames = F))
}

####===== 4. Plot Functions =====####

barplot_witherrorbars = function(midbars, minbars, maxbars, legend.text, colors){
  yminlim = 0 ; ymaxlim = 0
  if(any(midbars<0)){
    yminlim = -.2 
    # yminlim = -.12
  }
  if(any(midbars>0)){
    ymaxlim = .2
    #ymaxlim = .12
  }
  
  par(mar=c(5.1, 4.1, 5.1, 5.1), xpd=F)
  ze_barplot <- barplot(as.matrix(midbars), beside=T,col=colors, 
                        ylim=c(yminlim,ymaxlim+.01) , ylab="Bias",
                        space = c(0, 1.5), xlab = 'MNAR Condition')
  abline(h = 0, lty=1)
  if(any(midbars<0)){
    abline(h = -.05, lty = 2) ; abline(h = -.1, lty = 3)
  }
  if(any(midbars>0)){
    abline(h = .05, lty = 2) ; abline(h = .1, lty = 3)
  }
  par(mar=c(5.1, 4.1, 5.1, 5.1), xpd=TRUE)
  #points(x=ze_barplot[row.ind, col.ind], y=midbars[row.ind,col.ind], pch = 17)
  legend('topright', legend = legend.text, fill = colors,
         col = colors, inset=c(-0.13,.13), bty = 'n')
  error.bar(ze_barplot, midbars, upper = maxbars, lower = minbars)
}

#A function to add arrows on the chart
error.bar <- function(x, y, upper, lower=upper, length=0.05){
  arrows(x,upper, x, lower, angle=90, code=3, length=length)
}



