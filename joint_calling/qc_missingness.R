## fraction of missing individuals at each site

#cases <- read.table("~/Desktop/tmp/cases.all.lmiss", header=T) ## all
cases <- read.table("~/Desktop/tmp/cases.filt.lmiss", header=T) ## qc filtered

cases$CHR_POS <- paste(cases$CHR, cases$POS, sep=':')
cases <- cases[,c("CHR_POS", "N_MISS")]
colnames(cases) <- c("CHR_POS", "cases_miss")

#mgrb <- read.table("~/Desktop/tmp/mgrb.all.lmiss", header=T)
mgrb <- read.table("~/Desktop/tmp/mgrb.filt.lmiss", header=T) ## qc filtered

mgrb$CHR_POS <- paste(mgrb$CHR, mgrb$POS, sep=':')
mgrb <- mgrb[,c("CHR_POS", "N_MISS")]
colnames(mgrb) <- c("CHR_POS", "mgrb_miss")

case.ctrl <- merge(cases, mgrb, all=FALSE, by=c("CHR_POS"))
case.ctrl <- case.ctrl[case.ctrl$cases_miss>0 | case.ctrl$mgrb_miss>0,]

plot(case.ctrl$cases_miss/998, case.ctrl$mgrb_miss/5142)
cor.test(case.ctrl$cases_miss/998, case.ctrl$mgrb_miss/5142, type="spearman")
abline(lm(as.numeric(case.ctrl$cases_miss/998) ~ as.numeric(case.ctrl$mgrb_miss/5142)), col="red")

## difference in proportions between cases and controls: 2-sided binomial test
# For a given site, consider s total number of cases, t total number of controls and x = fraction missing
# We can test for this independence by performing a two‐sided Binomial test on the number of 
# samples with non-missing GT at given site, x.
#BinomTest = k = x, n = x + y, p = s/(s + t)
s=998
t=5142
p=s/(s + t)
n=s+t

bt.pvals <- NULL

for (i in 1:nrow(case.ctrl)) {
    x = s - case.ctrl[i,]$cases_miss #cases with no missing GT
    y = t - case.ctrl[i,]$mgrb_miss #controls with no missing GT
    n=x+y
    pval <- binom.test(x, n, p, alternative="two.sided")$p.value
    bt.pvals <- append(bt.pvals, pval)
}

hist(bt.pvals)

## fisher test
fe.pvals <- NULL

for (i in 1:nrow(case.ctrl)) {
    my.counts <- matrix(c(case.ctrl[i,]$cases_miss, s-case.ctrl[i,]$cases_miss, case.ctrl[i,]$mgrb_miss, t-case.ctrl[i,]$mgrb_miss), ncol=2, byrow=TRUE)
    fe.p <- fisher.test(my.counts, alternative="two.sided", conf.int=T, or)$p.value
    fe.pvals <- append(fe.pvals, fe.p)
}

hist(fe.pvals)

##-----------------------
pvals <- fe.pvals
df <- data.frame(CHR_POS=case.ctrl$CHR_POS, pvals)
df$p.adj <- p.adjust(pvals, method="bonferroni")
df <- df[order(df$p.adj),]

## sites to exclude
sites <- df[df$p.adj<0.001,"CHR_POS"]

## sites with GT missingness > 5% are excluded
case.threshold = 0.05*s
mgrb.threshold = 0.05*t

excluded <- case.ctrl[sites,]
nrow(excluded[excluded$cases_miss>case.threshold,])/nrow(excluded)
nrow(excluded[excluded$mgrb_miss>mgrb.threshold,])/nrow(excluded)

## cases sites not excluded by GT missingness filter
excluded[excluded$cases_miss<case.threshold,]

## control sites not excluded ""
excluded[excluded$mgrb_miss<mgrb.threshold,]
