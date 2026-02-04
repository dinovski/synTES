## length by gene
#lengths<-read.table('~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/annotation_files/hg19.genelengths.txt')
#colnames(lengths)<-c("gene", "length")

## length by exon
lengths<-read.table('~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/annotation_files/length_by_exon.txt')
colnames(lengths)<-c("gene", "length")

mean(lengths$length)

lengths[grep("PTPR", lengths$gene),]
mean(lengths[grep("PTPR", lengths$gene),"length"])

lengths[grep("OSBP", lengths$gene),]
mean(lengths[grep("OSBP", lengths$gene),"length"])

## ranked variants
vars<-read.table("~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/top_vars.garvan.no_fe.txt", header=T)

var.tab<-data.frame(table(vars$GL))
colnames(var.tab)<-c("gene", "variants")

#var.tab[!var.tab$gene %in% lengths$gene,]
var.len<-merge(var.tab, lengths, by="gene")

##------------
## top 10 sig genes: cases v. MGRB
sig.genes <- factor(vars[1:10,"GL"])
#sig.genes <- sample(vars$GL, 10) #random sample

sig.var.len<-var.len[var.len$gene %in% sig.genes,]

plot(sig.var.len$length, sig.var.len$variants)
abline(lm(sig.var.len$variants ~ sig.var.len$length))
summary(lm(sig.var.len$variants ~ sig.var.len$length))
summary(lm(sig.var.len$variants ~ sig.var.len$length))$r.squared

anova(lm(sig.var.len$variants ~ sig.var.len$length))
plot(lm(sig.var.len$variants ~ sig.var.len$length))

## tot variants v. gene length
hist(sig.var.len$length)
mean(sig.var.len$length)
sig.var.len[sig.var.len$gene %in% sig.genes,]

##------------
## bottom 10 sig genes: cases v. MGRB
nonsig.genes<-factor(var.len[(nrow(var.len)-9):nrow(var.len),"gene"])
nonsig.var.len<-var.len[var.len$gene %in% nonsig.genes,]

plot(nonsig.var.len$length, nonsig.var.len$variants)
abline(lm(nonsig.var.len$variants ~ nonsig.var.len$length))
summary(lm(nonsig.var.len$variants ~ nonsig.var.len$length))
summary(lm(nonsig.var.len$variants ~ nonsig.var.len$length))$r.squared

anova(lm(nonsig.var.len$variants ~ nonsig.var.len$length))

## most v. least significant # variants and # genes
t.test(sig.var.len$variants, nonsig.var.len$variants)$p.value
t.test(sig.var.len$length, nonsig.var.len$length)$p.value

##------------------
## Permutation of 10 randomly sampled genes: cases v. MGRB
n.perm=1000
p.perm<-NULL

for (i in 1:n.perm) {
    r.genes <- sample(var.len$gene, 10)
    r.var.len <- var.len[var.len$gene %in% r.genes,]
    p.p <- anova(lm(r.var.len$variants ~ r.var.len$length))$`Pr(>F)`[1]
    p.perm <- append(p.perm, p.p)
}

## monte carlo p value
length(p.perm[p.perm<0.05])/length(p.perm)
mean(p.perm < 0.05)

pval.post.perm=(rank(p.perm, ties.method="first")+.5)/(length(p.perm)+1)
median(pval.post.perm)

