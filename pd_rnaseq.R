#!/bin/bash/RScript
library(WGCNA)
library(Biobase)
library(limma)
library(GEOquery)
library(samr)
library(gplots)
library(scatterplot3d)
library(class)
library(DAVIDQuery)

# http://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE6613
# 50 patients with Parkinson's disease, 
# 33 with neurodegenerative diseases other than PD
## 22 healthy controls

gset<-getGEO('GSE6613', AnnotGPL=TRUE, GSEMatrix=TRUE)
gset<-gset[[1]]
exp<-exprs(gset)

# gene info
gene.info<-fData(gset)
gene.names <- data.frame(probe=gene.info[,1], gene=gene.info[,3])

# GO function info
gene.go<-gene.info[,16:17]

## select PD and healthy controls only

# feature data
colnames(fData(gset))
colnames(gset)

# phenotype data
pdata<-pData(gset)
colnames(pdata)

# get disease status
status<-pdata$characteristics_ch1
df<-as.data.frame(status)

# annotate sample status
samples<-rownames(t(exp))
sm.df<-data.frame(samples, status)

#pd<-sm.df$status == "Parkinson's disease"
#ctrl<-sm.df$status == "healthy control"

## select all cases or just PD
#sm.df$class<-apply(sm.df, 1, function(x) if ( x[2] == "Parkinson's disease" | x[2] == "neurological disease control") { return("PD") } else { return("control") } )
sm.df$class<-apply(sm.df, 1, function(x) if ( x[2] == "Parkinson's disease" ) { return("PD") } else { return("control") } )

# add numeric class (for SAM)
sm.df$n.class<-apply(sm.df, 1, function(x) if ( x[3] == "PD" ) { return(1) } else { return(0) } )

# change sample IDs to case/control status
sm.df$class<-paste(sm.df$class, 1:nrow(sm.df), sep=".")
colnames(ge) <- sm.df[which(sm.df$sample %in% colnames(ge)),"class"]

# check overall expression across all samples
boxplot(log2(ge), las=3,cex.axis=0.8, col="lightgreen")

plot(hclust(as.dist(1 - cor(log2(ge), method = "pearson")), method="ward.D2"), label=colnames(ge))

## remove outlier
sample.sel <- sm.df[sm.df$samples=="GSM153508","class"]
ge<-ge[,!colnames(ge) %in% sample.sel]
sm.df<-sm.df[!sm.df$class %in% sample.sel,]

## technical variation is high for genes with low average expression intensities 
## only genes with intensities of ≥100 in at least one sample were kept
ge <- ge[apply(ge, MARGIN=1, function(x) { any(x >= 100) }),]

probes <- gene.names[gene.names$gene=="PTPRS" | gene.names$gene=="PTPRR","probe"]
d<-data.frame(ge[rownames(ge) %in% probes,])
t.test(d[,grep("control", colnames(d))], d[,grep("PD", colnames(d))])

## do not pass filter

save.image("~/Desktop/pd_rnaseq.RData")

##########################
##  inferential statistics
class<-as.factor(colnames(ge))

## PCA: columns = variables (genes)
pca<-prcomp(t(log2(ge)), scale=T)

plot(pca$x[,1], pca$x[,2], col=class, pch=19)
legend("topright", legend=levels(class), pch=19, pt.lwd=2, lty=NULL, cex=0.5, col=seq_along(levels(class)))

plot(pca)

pca.rpm=prcomp(log2(ge),scale=T)
sc3=scatterplot3d(pca.rpm$x[,1:3],pch=20,highlight.3d=TRUE,cex.symbol=2)
s3d.coords = sc3$xyz.convert(pca.rpm$x[,1:3])
text(s3d.coords$x,s3d.coords$y,labels=sm.df$class,cex=0.8,pos=4)

######
## t-test PD v controls
# 1=rows=genes
tt.pvals<-apply(ge, 1, function(x) t.test(x ~ gsub("\\..*", "", class))$p.value)

hist(tt.pvals, col="lightgreen", breaks=50)

df.pvals<-data.frame(tt.pvals)

# add bonferroni and FDR corrected
df.pvals$BF<-c(p.adjust(df.pvals$tt.pvals, method = "bonferroni"))
df.pvals$BH<-c(p.adjust(df.pvals$tt.pvals, method = "BH"))

df.pvals$probe <- rownames(df.pvals)
df.pvals <- merge(df.pvals, gene.names, by="probe", all.x=TRUE)

# sort pvals lowest to highest
df.pvals<-df.pvals[ order(df.pvals$tt.pvals), ]

df.pvals[df.pvals$gene=="PTPRS",]
df.pvals[df.pvals$gene=="PTPRR",]

# top genes from t test all samples
# scherzer used P < 0.005 = 240 genes
top.pvals<-df.pvals[df.pvals$tt.pvals<0.005,]

sel.tt<-order(tt.pvals, decreasing=F)
sel.tt<-tt.pvals<0.005
ge.top<-ge[,sel.tt]

#######################
# top genes by variance
rownames(ge) <- gene.names[rownames(ge) %in% gene.names$probe,"gene"]

vars<-apply(ge, 1, var)
select<-order(vars,decreasing=T)[1:500]

topvars<-ge[select,]

######
## hierarchical clustering of top genes from the t test

# dist() calculates the euclidean distances between the matrix rows
# (columns=variables,rows=observations/data points)
# samples=rows/observations and genes=cols/variables

# convenience function to calculate correlation distance
corr.dist=function(x) { as.dist(1-cor(x)) }

d<-dist(ge.top) # dist() calculates dist betwen matrix rows (samples)
d.corr<-corr.dist(t(ge.top)) # cor() calculates dist between columns
d.log<-dist(log2(ge.top+1))

labels<-rownames(ge.top)

plot(hclust(d,method="average"),label=sm.df$class, main="Average, count")
plot(hclust(d,method="ward.D2"),label=sm.df$class, main="Ward,count")

plot(hclust(d.corr,method="average"),label=sm.df$class, main="Average, count")
plot(hclust(d.corr,method="ward.D2"),label=sm.df$class, main="Ward,count")

plot(hclust(d.log,method="average"),label=sm.df$class, main="Average, count")
plot(hclust(d.log,method="ward.D2"),label=sm.df$class, main="Ward,count")

######
## kmeans top 2 genes ST13 (208666_s_at) and HIST1H3B (208576_s_at )
head(df.pvals)

## select top2 genes        
top.sel<-rownames(t(log2(ge)) %in% rownames(df.pvals[1:2,]))

# select only those genes from ge

top2<-t(log2(ge))[top.sel,]
fit.top2<-kmeans(t(top2),2)

fit.e=kmeans(log2(ge.top),2)

# assign cluster ID to sample
km.df<-data.frame(CLASS=sm.df$class,CLUST.ID=fit.e$cluster)

plot(t(top2), pch=20,col=ifelse(fit.e$cluster==1,"blue","green"))
points(fit.e$centers,pch='x',cex=2,col='red')

fit.loge=kmeans(log2(ge.top+1),2)
df<-data.frame(CLASS=sm.df$class,CLUST.ID=fit.loge$cluster)
plot(t(top2), pch=20,col=ifelse(fit.loge$cluster==1,"blue","green"))

############
## SAMR: correlate expression with group indicator (PD versus healthy)

## samr usage help came from: http://tanlab.ucdenver.edu/labHomePage/teaching/CANB7640/WORKSHOP/CLASS03/
# manual: http://statweb.stanford.edu/~tibs/SAM/sam.pdf

library(samr)

# x=pxn feature matrix (columns=samples)
#input=50 PD cases and 21 controls

x = t(ge)

# class label: convert to numeric (1,2)
y = as.numeric(sm.df$n.class+1)

#gene names
genes<-gene.names[,2]

# gene ids are rownames
data.samr <- list(x = x,	y = y, geneid = gene.names[,1],	genenames = genes, logged2 = FALSE)

# two class unpaired with 100 permutations: calculate d value
samr.obj<-samr(data.samr, resp.type="Two class unpaired", nperms=100, assay.type = 'array')			

### FOLD CHANGE values
fold.change<-as.data.frame(samr.obj$foldchange)

# get delta values: distance from 45 degree line that defines SAM threshold
# number of significant genes and the false positive rate for a number of values of delta
delta.table <- samr.compute.delta.table(samr.obj)	
delta.table

# qqplot of observed versus expected d values

samr.plot(samr.obj, 0.3)					

del<-0.3
samr.table<-samr.compute.siggenes.table(samr.obj, del, data.samr, delta.table)

# get gene names
names<-NULL

for (i in samr.table$genes.up[,1]) {
  probe<-rownames(t(ge))[i]
  gene<-as.character(gene.names[gene.names[,1]==probe,][,2])
  samr.names<-append(samr.names, gene)
}

samr.names

# test diff num deltas from 0.001 to 10
deltas<-10^(seq(-3,1,by = 0.1))
sig.genes<-NULL

# get significance tables for diff delta values
for (delta in deltas) {
  
  siggenes.table<-samr.compute.siggenes.table(samr.obj, delta, data.samr, delta.table)
  sig.genes<-c(sig.genes,siggenes.table$ngenes.up + siggenes.table$ngenes.lo)
}

# plot results of delta vs. significant genes
plot(deltas, sig.genes, log = 'x', xlab = 'delta', ylab = '# significant genes')
data.frame(deltas, sig.genes)

########
# siggenes SAM analysis for 2-class unpaired; assumes unequal variance; columns=samples

cl<-as.numeric(sm.df$n.class)
sam.out <- sam(t(ge),cl, B=100, rand=123, gene.names=gene.names )

plot(sam.out)
sam.out

# SAM Analysis for the Two-Class Unpaired Case Assuming Unequal Variances 

# Delta    p0   False Called   FDR
# 1    0.1 0.943 11530.5  12600 0.863
# 2    0.2 0.943  935.54   1339 0.659
# 3    0.4 0.943    9.64     28 0.325
# 4    0.5 0.943    0.67      5 0.126
# 5    0.6 0.943    0.67      5 0.126
# 6    0.8 0.943       0      1     0
# 7    0.9 0.943       0      1     0
# 8    1.0 0.943       0      1     0
# 9    1.2 0.943       0      1     0
# 10   1.3 0.943       0      0     0

# Generate the Delta plots for Delta = 0.4
plot(sam.out, 0.4)

# Get information about the genes called significant based on delta value
sam.sum4<-summary(sam.out, 0.4)
sam.sum5<-summary(sam.out, 0.5)

# get rows containing the genes called differentially expressed
sam.sum4@row.sig.genes
sam.sum5@row.sig.genes

# and their names
gene.names[sam.sum4@row.sig.genes,]
gene.names[sam.sum5@row.sig.genes,]

# probe   gene
# 4587    205060_at   PARG
# 4925  205398_s_at  SMAD3
# 8162  208666_s_at   ST13
# 16507 217140_s_at  VDAC1
# 17287   217922_at MAN1A2

gene.go[rownames(gene.go)=="217922_at",]

par(mfrow=c(2,3))
boxplot( ge[,c("205060_at")] ~ class, col=c("lightblue", "orange"), main="PARG expression" )
boxplot( ge[,c("205398_s_at")] ~ class, col=c("lightblue", "orange"), main="SMAD3 expression" )
boxplot( ge[,c("208666_s_at")] ~ class, col=c("lightblue", "orange"), main="ST13 expression" )
boxplot( ge[,c("217140_s_at")] ~ class, col=c("lightblue", "orange"), main="VDAC1 expression" )
boxplot( ge[,c("217922_at")] ~ class, col=c("lightblue", "orange"), main="MAN1A2 expression" )

oldpar=par(mfrow=c(1,2),las=3,cex.axis=0.8)
par(oldpar)

################
## logistic regression model on top genes from t test
class<-sm.df$n.class

# single gene (ST13)
M1<-glm(class ~ ge[,which.min(tt.pvals)],family="binomial")

# 243 top genes
M<-glm(class ~ ., data=ge.top,family="binomial")

# top20 genes
M20<-glm(class ~ ., data=top20, family="binomial")
# perfect sepration; ie. we still get the model but the coefficient estimates are inflated: penalized regression

lr.out<-as.data.frame(as.numeric(predict(M,type="response")>0.5))

# compare output to known class to see how well we identify cases versus controls for top 100 genes by p value

assess.prediction=function(truth,predicted) {
  predicted = predicted[ ! is.na(truth) ]
  truth = truth[ ! is.na(truth) ]
  truth = truth[ ! is.na(predicted) ]
  predicted = predicted[ ! is.na(predicted) ]
  cat("Total cases that are not NA: ",length(truth),"\n",sep="")

  cat("Correct predictions (accuracy): ",sum(truth==predicted),
      "(",signif(sum(truth==predicted)*100/length(truth),3),"%)\n",sep="")
 
  TP = sum(truth==1 & predicted==1)
  TN = sum(truth==0 & predicted==0)
  FP = sum(truth==0 & predicted==1)
  FN = sum(truth==1 & predicted==0)
  P = TP+FN # total number of positives in the truth data
  
  N = FP+TN # total number of negatives
  cat("TPR (sensitivity)=TP/P: ", signif(100*TP/P,3),"%\n",sep="")
  cat("TNR (specificity)=TN/N: ", signif(100*TN/N,3),"%\n",sep="")
  cat("PPV (precision)=TP/(TP+FP): ", signif(100*TP/(TP+FP),3),"%\n",sep="")
  cat("FDR (false discovery)=1-PPV: ", signif(100*FP/(TP+FP),3),"%\n",sep="")
  cat("FPR =FP/N=1-TNR: ", signif(100*FP/N,3),"%\n",sep="")
}

# single gene (ST13)
assess.prediction(class, as.numeric(predict(M1,type="response")>0.5))
# Total cases that are not NA: 71
# Correct predictions (accuracy): 50(70.4%)
# TPR (sensitivity)=TP/P: 100%
# TNR (specificity)=TN/N: 0%
# PPV (precision)=TP/(TP+FP): 70.4%
# FDR (false discovery)=1-PPV: 29.6%
# FPR =FP/N=1-TNR: 100%

# top 243 genes from t-test
assess.prediction(class, as.numeric(predict(M,type="response")>0.5))
# Total cases that are not NA: 71
# Correct predictions (accuracy): 71(100%)
# TPR (sensitivity)=TP/P: 100%
# TNR (specificity)=TN/N: 100%
# PPV (precision)=TP/(TP+FP): 100%
# FDR (false discovery)=1-PPV: 0%
# FPR =FP/N=1-TNR: 0%

######
gene.names[gene.names[,2]=="ST13",]
probe gene
# 6566 207040_s_at ST13
# 8162 208666_s_at ST13
# 8163 208667_s_at ST13

"208667_s_at" %in% colnames(ge.top)

##########
## heatmap: gplots
sel.tt<-order(tt.pvals, decreasing=F)[1:20]
#sel.tt<-tt.pvals<0.005

top20<-ge[,sel.tt]

top20.probes<-data.frame(colnames(top20))

# get gene names
names<-NULL
top20.genes<-NULL

for (probe in top20.probes[,1]) {
  gene<-as.character(gene.names[gene.names[,1]==probe,][,2])
  print(gene)
  top20.genes<-append(top20.genes, gene)
}

y.lab<-as.vector(top20.genes)

heatmap.2(as.matrix(top20), labCol = y.lab)


# generates a vector of n colors transitioning from red, through black,to green
redgreen <- function(n) {
  c( hsv(h=0/6, v=seq(1,0,length=n/2) ),hsv(h=2/6, v=seq(0,1,length=n/2) ) )
}

heatmap.2(as.matrix(top20),trace="none",labCol=y.lab,
          col=redgreen(100),scale="column",
          distfun=dist, hclustfun = hclust)

## leave n samples out
df.cv<-ge.top # top 243 genes
df.cv<-top20 # top 20 genes
df.cv<-topvars # top 500 variances

n = 0
n.out = 5
Nrep = 1000

for ( i in 1:Nrep ) {
  # randomly choose 5 observations to withhold and keep as the test set:
  leave.out = sample(nrow(df.cv),size=n.out)
  
  pred = knn(df.cv[-leave.out,1,drop=F],
             df.cv[leave.out,1,drop=F],class[-leave.out],k=1)
  n = n + sum( pred==class[leave.out] )
}

n/(n.out*Nrep)


###########
## WGCNA ##
###########
gene.matrix<-as.matrix(t(log2(ge)))

# check for outliers (inter-array correlation)
iac<-cor(gene.matrix,use="p")
hist(iac,sub=paste("Mean=",format(mean(iac[upper.tri(iac)]),digits=3)))
cluster1<-hclust( as.dist(1-iac) )
plot(cluster1)

# filter total genes using ranked mean expression; top 5000
keep.genes<-rank(-rowMeans(gene.matrix))<=5000
my.keep<-gene.matrix[keep.genes,]

gene.names.keep<-gene.names[keep.genes,]

# transpose for wgcna: cols=genes
exp.data<-t(my.keep)

####
## Analysis of network topology: to pick proper soft-thresholding power

# Choose a set of soft-thresholding powers
powers = c(c(1:10), seq(from = 12, to=20, by=2))

# Call the network topology analysis function
sft = pickSoftThreshold(exp.data, powerVector = powers, verbose = 5)

# Plot the results:
sizeGrWindow(9, 5)
par(mfrow = c(1,2));
cex1 = 0.9;

# Scale-free topology fit index for different soft-thresholding powers
# scale free= network's degree distribution follows a power law
# The fraction P(k) of nodes in teh network having k connections to other nodes foes for large values of k as P(k)~k^-gamma

plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"));
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red");

# line for an R^2 cut-off of h
abline(h=0.90,col="red")

# Mean connectivity as a function of the soft-thresholding power
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")

####
## CONSTRUCT NETWORK

# a network can be represented by an adjacency matrix: encodes whether/how a pair of nodes is connected. 
# power adjacency function takes the absolute value of the correlation coefficient & raises it to a certain power
# pearson correlation matrix is dichotomized -> unweighted=1 if nodes connected, 0 if not
# or transformed continuously with power adjacency function->weighted=connection strength
# network construction:try changing min module size and split level, and dendrogram cut height

# can use an adjacency matrix or topological overlap matrix to measure network interconnectedness
# mergeCutHeight is the threshold (try .25) for merging modules

## based on the network topology for various soft-thresholding powers, I started with 8, the lowest power for which 
# the scale-free topolgy fit index curve flattens out when it reaches ~ 0.90

k=softConnectivity(datE=exp.data,power=8)

# Plot a histogram of k and a scale free topology plot
sizeGrWindow(10,5)
par(mfrow=c(1,2))
hist(k)
scaleFreePlot(k, main="Check scale free topology\n")

# use automatic blockwiseModules one-step function for large data set (10k genes here)
net = blockwiseModules(exp.data, power = 8,
                       TOMType = "signed", minModuleSize = 30,
                       reassignThreshold =10, mergeCutHeight = 0.25,
                       numericLabels = TRUE, pamRespectsDendro = FALSE,
                       saveTOMs = TRUE,
                       saveTOMFileBase="TOM", verbose=3, ds=3)
# output: 
# net$ colors contains module assignment and net$MEs contains model eigengenes of the modules 

# result = 23 modules for 10k genes and power=6
# 13 modules for 5k genes and power=8

####
## VISUALIZE MODULES
table(net$colors)

mergedColors = labels2colors(net$colors)
plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],
                    "Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)

#save modules and get eigengene info
genes=colnames(exp.data)

moduleLabels = net$colors
moduleColors = labels2colors(net$colors)

#  mymodules=cbind(genes,moduleColors) # labels + colors

#get Module Eigengenes
MEs0<-moduleEigengenes(exp.data, moduleColors)$eigengenes
MEs<-orderMEs(MEs0)

# MEs = net$MEs;
geneTree = net$dendrograms[[1]];

save(MEs, moduleLabels, moduleColors, geneTree,
     file = "~/Dropbox/brandeis/RBIF114/pd_network.RData")

#correlate with phenotype

# 1=PD and 0=control
phenotype=as.data.frame(sm.df$n.class)

moduleTraitCor<-cor(MEs, phenotype, use = "p")
moduleTraitPvalue<-corPvalueStudent(moduleTraitCor, 71)

sizeGrWindow(10,6)
# Will display correlations and their p-values
textMatrix = paste(signif(moduleTraitCor, 2), "\n(",
                   signif(moduleTraitPvalue, 1), ")", sep = "");
dim(textMatrix) = dim(moduleTraitCor)
par(mar = c(6, 8.5, 3, 3));
# Display the correlation values within a heatmap plot
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = rownames(ge),
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.5,
               zlim = c(-1,1),
               main = paste("Module-trait relationships"))

#######
# export to cytoscape: edge file and node file
# user can specify weights and node colors

## calculate topological overlap matrix from expression data

# note: can recalculate topological overlap without re-running entire analysis
TOM<-TOMsimilarityFromExpr(exp.data, power=8)

# Read in the annotation file
annot = gene.names.keep;
names(annot)<-c("probe", "gene_symbol");

# Select modules
unique(moduleColors)

#modules.pos = c("black", "blue", "greenyellow")
#modules.neg=c("brown","turqoise","red")
modules=moduleColors

# Select module probes
probes = annot$probe
inModule = is.finite(match(moduleColors, modules))
modProbes = probes[inModule]
modGenes = annot$gene_symbol[inModule]

## get probes for given module
colnames(exp.data)[moduleColors=="black"]

# Select the corresponding Topological Overlap
modTOM = TOM[inModule, inModule]

dimnames(modTOM) = list(modProbes, modProbes)

# Export the network into edge and node list files for Cytoscape
# start with adjacency threshold = 0.5 then visualize network at 0.60, 0.70, and 0.80
# threshold = weighted correlation coefficient 
# If too low, you will get a huge network with many, many links; if too high, network will be sparse

# import edges file as network into cytoscape; import nodes file as table
# edit node color under style: column=nodeAttribute and MappingType=passthrough mapping

cyt<-exportNetworkToCytoscape(modTOM,
                              edgeFile = "~/Dropbox/brandeis/RBIF114/CytoscapeInput-edges_pd5000.txt", 
                              nodeFile = "~/Dropbox/brandeis/RBIF114/CytoscapeInput-nodes_pd5000.txt", 
                              weighted = TRUE,
                              threshold = 0.5, 
                              nodeNames = modProbes, 
                              altNodeNames = modGenes,
                              nodeAttr = moduleColors[inModule],includeColNames = TRUE)

# threshold = 0.5 resulted in 31 nodes and 152 edges






