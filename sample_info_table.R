
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/sample_info/'

## MGRB controls
mgrb_tab <- read.csv(paste0(inPath, '/MGRB/MGRB_info.txt'), header=TRUE, sep='\t', stringsAsFactors=FALSE)
mgrb_tab$sex <- ifelse(mgrb_tab$isFemale=="1", "Female", "Male") #n=1824
table(mgrb_tab$inMGRBphase2) ## ZAAAA and ZAAAB are not in MGRB phase 2
mgrb_tab <- mgrb_tab[mgrb_tab$inMGRBphase2=="1",]

table(mgrb_tab$cohort)
table(mgrb_tab$sex)min(mgrb_tab$AgeAtCollectionYears, na.rm=T)
max(mgrb_tab$AgeAtCollectionYears, na.rm=T)
hist(mgrb_tab$AgeAtCollectionYears)
abline(v=mean(mgrb_tab$AgeAtCollectionYears, na.rm=T), col="red")

## CASES
cases_tab <- read.table(paste0(inPath, '/ALL/pdseq_sample_info_all.txt'), header=TRUE, stringsAsFactors=FALSE)
case_ids <- read.table(paste0(inPath, '/ALL/pd_case_ids.txt'), header=FALSE, stringsAsFactors=FALSE)

## samples used in analysis only
#cases_tab <- cases_tab[cases_tab$sample_id %in% case_ids[,1],]

## update genePD brain data
genepd <- read.table('~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/rna_seq/PD/genepd/Myers-Lab-PD_brain_ids.txt', sep='\t', header=TRUE, stringsAsFactors=FALSE)
genepd[,c("RIN", "PMI", "age_at_death")] <- lapply(genepd[,c("RIN", "PMI", "age_at_death")], as.numeric)
genepd <- genepd[grep("C_", genepd$brain_ID, invert=TRUE),] ## exclude controls
genepd <- genepd[genepd$brain_ID != "6547",]

genepd$brain_ID[!genepd$brain_ID %in% cases_tab$sample_id]
all(genepd$brain_ID %in% cases_tab$sample_id)

colnames(genepd)[colnames(genepd)=="brain_ID"]<-"sample_id"
colnames(genepd)[colnames(genepd)=="SEX"]<-"sex"
colnames(genepd)[colnames(genepd)=="age_at_death"]<-"age"
genepd <- genepd[,c("sample_id", "sex", "age")]

## all samples are male
cases_tab[cases_tab$sample_id %in% genepd$sample_id,"sex"]
cases_tab$sex[cases_tab$sample_id=="03_08"]<-"Male"

cases_tab$age <- ifelse(cases_tab$sample_id %in% genepd$sample_id, genepd$age, cases_tab$age)
cases_tab$source[cases_tab$sample_id %in% genepd$sample_id]<-"brain_rnaseq"
#cases_tab$cohort <- gsub("\\_.*", "", cases_tab$cohort)

#write.table(cases_tab, file='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/sample_info/ALL/pdseq_sample_info_499cases.txt', quote=F, row.names=F, sep='\t')
#write.table(cases_tab, file='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/sample_info/ALL/pdseq_sample_info_all.txt', quote=F, row.names=F, sep='\t')

## excluded case pop outliers
cases_tab <- read.table('~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/sample_info/ALL/pdseq_sample_info_499cases.txt', header=TRUE)
nrow(cases_tab[is.na(cases_tab$age),]) #52/499 with no age info
## missing age by cohort 
## age diff by cohort (UPenn=onset (both avail), genePD=death, scherzer=enrollment)
mean(cases_tab[cases_tab$cohort=="upenn","age"], na.rm=T) ## mean age onset UPenn
table(gsub("\\_.*", "", cases_tab[is.na(cases_tab$age),"cohort"]))

nrow(cases_tab[is.na(cases_tab$sex),])
table(cases_tab$sex)
table(cases_tab$cohort)

dat <- data.frame(table(cases_tab$sex))
colnames(dat)<-c("condition", "value")
dat$id<-"sex"
dat$frequency <- round(dat$value/sum(dat$value),3)*100

ggplot(dat, aes(x = id, y = value, fill = condition, label = frequency)) +
    geom_bar(stat = "identity", width=0.5) + coord_flip() + ylab("") + xlab("") +
    scale_fill_manual(values=c("salmon", "slateblue")) +
    geom_text(size=5, position = position_stack(vjust = 0.5)) +
    theme(panel.grid.major=element_blank(), panel.grid.minor=element_line(color="gray"),
      panel.background=element_blank(), 
      axis.line=element_line(colour="white"),
      legend.text=element_text(size=14),
      legend.title=element_blank(),
      plot.title = element_text(size=12, face = "bold"),
      axis.text=element_text(size=14, family="sans", colour="black"), 
      axis.title.y=element_blank(), aspect.ratio=0.3,
      axis.title.x=element_blank())


##-----------------------
exp_design <- data.frame(row.names=tab$GEO_ID,
                         ID=tab$GEO_ID,
                         status=ifelse(tab$status=="pd_case", 1, 0),
                         RIN=ifelse(tab$RIN>7, 1, 0),
                         AGE=tab$age_at_death,
                         PMI=tab$PMI)
factor_vars <- c("status", "RIN")
exp_design[,factor_vars] <- lapply(exp_design[,factor_vars], as.factor)

## case/control status versus sex
chisq.test(exp_design$status, exp_design$SEX, simulate.p.value=T)