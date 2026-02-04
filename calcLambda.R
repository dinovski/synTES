## lambda based on uniform or empirical null distribution

## If low-significance results are removed lambda increases as there are more significant results than expected

inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_2021/association/MGRB/'
tophits <- read.table(paste0(inPath, "fisher/top_vars.fe.garvan.no_clinvar.sim10000.txt"), header=T)
#tophits <- read.table(paste0(inPath, "fisher/top_vars.fe.garvan.sim10000.txt"), header=T)

estlambda2(tophits$pval, ppoints(tophits$pval)) ##uniform distribution

## qchisq is the inverse of the cumulative distribution function.
## This function takes a probability value as an argument, along with degrees of feedom, and returns a  
## value corresponding to that probability.
## eg. the value value corresponding to the 95th percentile of a distribution with 3 degrees of freedom = qchisq(0.95, 3)
    
p.o <- qchisq(tophits$pval, 1, lower.tail = FALSE)
p.e <- qchisq(tophits$sim_p, 1, lower.tail = FALSE)
#p.e <- qchisq(ppoints(length(tophits$pval)), 1, lower.tail = FALSE)
summary(lm(p.o ~ 0 + p.e))$coeff #lambda
median(p.o) / median(p.e)

#λ is defined as the median of the resulting chi-squared test statistic divided 
##by the expected median of the chi-squared distribution. 
#The median of a chi-squared distribution with one degree of freedom is 0.4549364
#A λ value can be calculated from z-scores, chi-square statistics, or p-values
median(p.o) / qchisq(0.5, 1) #lambda

median(qchisq(1-tophits$pval, 1)) / qchisq(0.5, 1)
median(qchisq(1-tophits$pval, 1)) / median(qchisq(1-tophits$sim_p, 1))

