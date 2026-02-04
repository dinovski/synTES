

## get heterozygosity outliers
df <- read.table('/data2/dina/ADPD/PDSEQ/joint_calling/results/QC/PCA/mgrb_phase2/jc_prune.het.tab', header=TRUE)

het_mu <- mean(df$F)
het_sd <- sd(df$F)
het_low=het_mu - 5 * het_sd
het_high=het_mu + 5 * het_sd

hist(df$F)
abline(v=het_mu, col="red")
abline(v=het_high, col="blue")
abline(v=het_low, col="blue")

df[df$F <= het_low | df$F >= het_high,]

