## gene based burden and variant based association tests
scriptsPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/dina_scripts/'
source(paste0(scriptsPath, 'pdseq_rrpat.R'))
source(paste0(scriptsPath, 'pdseq_fe_test_variants.R'))
source(paste0(scriptsPath, 'pdseq_cochran_armitage_test_variants.R'))
source(paste0(scriptsPath, 'pdseq_fe_test_genes.R'))
source(paste0(scriptsPath, 'qqunif_plot.R'))
## top hits from cases v. gnomad > test in PD||Jansen cases v. MGRB||internal controls
source(paste0(scriptsPath, 'pdseq_fe_test_top_variants.R'))
source(paste0(scriptsPath, 'pdseq_fe_test_top_genes.R'))

#analyze_variants(in_path, in_vars, in_rrpat, out_file, controls)
#controls= "gnomad" | "controls" | "mgrb" | "hex" where controls=internal controls
#analyze_genes(in_path, in_file, out_file, controls)
##----------------------------------------------------------------------------------------------------------------
## PDseq
##----------------------------------------------------------------------------------------------------------------

##--------------
## joint callset PD/MGRB
## all MAF < 0.01 with AC>0 in both cases and controls
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/fisher/'

## all MAF < 0.01 (excluding singletons)
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/all_maf_1/fisher/'

##--------------
## PDseq callset: variant level tests only (combine with MGRB and gnomad for gene based tests)
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/all_reads/'

## downsampling to median cov
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/downsampling_1/'

## downsampling to 2 million reads
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/downsampling_2/'

## downsampling to 1 million reads (~40X)
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/downsampling_3/'

## downsampling to 750k reads (~30X)
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/downsampling_4/'

## downsampling to 500k reads (~20X)
#inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/pdseq/association/downsampling_5/'

##----------------------------------------------------------------------------------------------------------------
## PDseq cases v. gnomad NFE non-neuro (n=44,779)
##----------------------------------------------------------------------------------------------------------------
## RRPAT: cases v. MGRB + gnomAD and MGRB v. gnomAD 
## cases v. gnomAD
rrpat_test(inPath, "variants.annot.filtered.gnomad.txt", "vars.gnomad.rrpat.txt")
analyze_variants(inPath, "variants.annot.filtered.gnomad.txt", "vars.gnomad.rrpat.txt", "top_vars.gnomad.txt", "gnomad")
#analyze_genes(inPath, "genes.annot.filtered.gnomad.txt", "top_genes.gnomad.txt", "gnomad")

## cases v. gnomAD: no functional effect prediction cutoff (cadd/polyhpen)
rrpat_test(inPath, "variants.annot.filtered.gnomad.no_fe.txt", "vars.gnomad.no_fe.rrpat.txt")
analyze_variants(inPath, "variants.annot.filtered.gnomad.no_fe.txt", "vars.gnomad.no_fe.rrpat.txt", "top_vars.gnomad.no_fe.txt", "gnomad")
#analyze_genes(inPath, "genes.annot.filtered.gnomad.no_fe.txt", "top_genes.gnomad.no_fe.txt", "gnomad")

## cases v. gnomAD: no pathogenic clinvar (to assess inflation)
rrpat_test(inPath, "variants.annot.filtered.gnomad.no_clinvar.txt", "vars.gnomad.no_clinvar.rrpat.txt")
analyze_variants(inPath, "variants.annot.filtered.gnomad.no_clinvar.txt", "vars.gnomad.no_clinvar.rrpat.txt", "top_vars.gnomad.no_clinvar.txt", "gnomad")
#analyze_genes(inPath, "genes.annot.filtered.gnomad.no_clinvar.txt", "top_genes.gnomad.no_clinvar.txt", "gnomad")

## cases v. gnomAD: no pathogenic clinvar, no functional effect cutoff
rrpat_test(inPath, "variants.annot.filtered.gnomad.no_clinvar.no_fe.txt", "vars.gnomad.no_clinvar.no_fe.rrpat.txt")
analyze_variants(inPath, "variants.annot.filtered.gnomad.no_clinvar.no_fe.txt", "vars.gnomad.no_clinvar.no_fe.rrpat.txt", "top_vars.gnomad.no_clinvar.no_fe.txt", "gnomad")

## synonymous variants (compare to non functional effect cutoff nonsynonymous)
analyze_variants(inPath, "synon.variants.annot.filtered.txt", "foo.txt", "top_synon.vars.gnomad.txt", "gnomad")

## missense variants (joint callset only)
analyze_variants(inPath, "missense.variants.annot.filtered.txt", "foo.txt", "top_missense.vars.gnomad.txt", "gnomad")

##----------------------------------------------------------------------------------------------------------------
## PDseq v. MGRB controls (RRPAT pvals are computed from PDseq + MGRB + gnomAD)
##----------------------------------------------------------------------------------------------------------------

## VEP mod/high effect
rrpat_test(inPath, "variants.annot.filtered.garvan.vep_mod_high.txt", "vars.garvan.vep_mod_high.rrpat.txt")
analyze_variants(inPath, "variants.annot.filtered.garvan.vep_mod_high.txt", "vars.garvan.no_vep_mod_high.rrpat.txt", "top_vars.fe.garvan.vep_mod_high.txt", "mgrb")
analyze_variants_cochran(inPath, "variants.annot.filtered.garvan.vep_mod_high.txt", "top_vars.cochran.garvan.vep_mod_high.txt", "mgrb")

## functional effect cutoff
rrpat_test(inPath, "variants.annot.filtered.garvan.txt", "vars.garvan.rrpat.txt")
analyze_variants(inPath, "variants.annot.filtered.garvan.txt", "vars.garvan.rrpat.txt", "top_vars.fe.garvan.txt", "mgrb")
analyze_variants_cochran(inPath, "variants.annot.filtered.garvan.txt", "top_vars.cochran.garvan.txt", "mgrb")
#analyze_genes(inPath, "genes.annot.filtered.garvan.txt", "top_genes.garvan.txt", "mgrb")

## functional effect cutoff; no pathogenic clinvar variants or genes
rrpat_test(inPath, "variants.annot.filtered.garvan.no_clinvar.txt", "vars.garvan.no_clinvar.rrpat.txt")
analyze_variants(inPath, "variants.annot.filtered.garvan.no_clinvar.txt", "vars.garvan.no_clinvar.rrpat.txt", "top_vars.fe.garvan.no_clinvar.txt", "mgrb")
analyze_variants_cochran(inPath, "variants.annot.filtered.garvan.no_clinvar.txt", "top_vars.cochran.garvan.no_clinvar.txt", "mgrb")
#analyze_genes(inPath, "genes.annot.filtered.garvan.no_clinvar.txt", "top_genes.garvan.no_clinvar.txt", "mgrb")

## no functional effect prediction cutoff
rrpat_test(inPath, "variants.annot.filtered.garvan.no_fe.txt", "vars.garvan.no_fe.rrpat.txt")
analyze_variants(inPath, "variants.annot.filtered.garvan.no_fe.txt", "vars.garvan.no_fe.rrpat.txt", "top_vars.fe.garvan.no_fe.txt", "mgrb")
analyze_variants_cochran(inPath, "variants.annot.filtered.garvan.no_fe.txt", "top_vars.cochran.garvan.no_fe.txt", "mgrb")
#analyze_genes(inPath, "genes.annot.filtered.garvan.no_fe.txt", "top_genes.garvan.no_fe.txt", "mgrb")

## no clinvar, no functional effect cutoff
rrpat_test(inPath, "variants.annot.filtered.garvan.no_clinvar.no_fe.txt", "vars.garvan.no_clinvar.no_fe.rrpat.txt")
analyze_variants(inPath, "variants.annot.filtered.garvan.no_clinvar.no_fe.txt", "vars.garvan.no_clinvar.no_fe.rrpat.txt", "top_vars.fe.garvan.no_clinvar.no_fe.txt", "mgrb")
analyze_variants_cochran(inPath, "variants.annot.filtered.garvan.no_clinvar.no_fe.txt", "top_vars.cochran.garvan.no_clinvar.no_fe.txt", "mgrb")
#analyze_genes(inPath, "genes.annot.filtered.garvan.no_clinvar.no_fe.txt", "top_genes.garvan.no_clinvar.no_fe.txt", "mgrb")

## missense REVEL>0.6
#rrpat_test(inPath, "variants.annot.filtered.garvan.revel.txt", "vars.garvan.revel.rrpat.txt")
#analyze_variants(inPath, "variants.annot.filtered.garvan.revel.txt", "vars.garvan.revel.rrpat.txt", "top_vars.garvan.revel.txt", "mgrb")

## missense REVEL>0.6, no clinvar
#rrpat_test(inPath, "variants.annot.filtered.garvan.revel_no_clinvar.txt", "vars.garvan.revel_no_clinvar.rrpat.txt")
#analyze_variants(inPath, "variants.annot.filtered.garvan.revel_no_clinvar.txt", "vars.garvan.revel_no_clinvar.rrpat.txt", "top_vars.garvan.revel_no_clinvar.txt", "mgrb")

## rare (MAF<0.0005); rare lof; singletons (joint callset)
#analyze_genes(inPath, "genes.annot.filtered.garvan.rare.txt", "top_genes.garvan.rare.txt", "mgrb")
#analyze_genes(inPath, "genes.annot.filtered.garvan.rare_lof.txt", "top_genes.garvan.rare_lof.txt", "mgrb")
#analyze_genes(inPath, "genes.annot.filtered.garvan.singletons.txt", "top_genes.garvan.singletons.txt", "mgrb")

## synonymous variants (compare to non functional effect cutoff nonsynonymous)
analyze_variants(inPath, "variants.annot.filtered.garvan.synon.txt", "foo.txt", "top_synon.vars.garvan.txt", "mgrb")
#analyze_genes(inPath, "variants.annot.filtered.garvan.synon.txt", "synon.genes.garvan.txt", "mgrb")

## MAf cutoff only
analyze_variants(inPath, "variants.annot.filtered.garvan.snvs.txt", "foo.txt", "top_snvs.vars.garvan.txt", "mgrb")

##-----------------
## jointcalling only:
## missense only variants (based on VEP)
#analyze_variants(inPath, "missense.variants.annot.filtered.txt", "foo.txt", "top_missense.vars.garvan.txt", "mgrb")

## known synonymous
#analyze_variants(inPath, "known.synon.variants.annot.filtered.txt", "foo.txt", "top_known.synon.vars.garvan.txt", "mgrb")

## combined synonymous and nonsynonymous variants
#analyze_variants(inPath, "combined.variants.annot.filtered.txt", "foo.txt", "top_combined.vars.garvan.txt", "mgrb")

## test tophits cases v. gnomAD in cases v. MGRB
#top_variants(inPath, "variants.annot.filtered.gnomad.txt", paste0(inPath, "top_vars.gnomad.txt"), "top_vars.gnomad.tophits.txt", "mgrb")
#top_variants(inPath, "variants.annot.filtered.gnomad.no_fe.txt", paste0(inPath, "top_vars.gnomad.no_fe.txt"), "top_vars.gnomad.no_fe.tophits.txt", "mgrb")
#top_variants(inPath, "variants.annot.filtered.gnomad.no_clinvar.txt", paste0(inPath, "top_vars.gnomad.no_clinvar.txt"), "top_vars.gnomad.no_clinvar.tophits.txt", "mgrb")

## test top genes based on variant test
#top_genes(inPath, "genes.annot.filtered.gnomad.no_fe.txt", paste0(inPath, "top_vars.gnomad.no_fe.txt"), "top_genes.top_vars.gnomad.no_fe.txt", "mgrb")
##test top genes based on gene-based test
#top_genes(inPath, "genes.annot.filtered.gnomad.no_fe.txt", paste0(inPath, "top_genes.gnomad.no_fe.txt"), "top_genes.top_genes.gnomad.no_fe.txt", "mgrb")
##------------

##----------------------------------------------------------------------------------------------------------------
## PDseq v. HEX controls (RRPAT pvals are computed from PDseq + MGRB + gnomAD)
##----------------------------------------------------------------------------------------------------------------
analyze_variants(inPath, "variants.annot.filtered.garvan.txt", "vars.garvan.rrpat.txt", "top_vars.hex.txt", "hex")
analyze_genes(inPath, "genes.annot.filtered.garvan.txt", "top_genes.hex.txt", "hex")

## no functional effect prediction cutoff
analyze_variants(inPath, "variants.annot.filtered.garvan.no_fe.txt", "vars.garvan.no_fe.rrpat.txt", "top_vars.hex.no_fe.txt", "hex")
analyze_genes(inPath, "genes.annot.filtered.garvan.no_fe.txt", "top_genes.hex.no_fe.txt", "hex")

## no pathogenic clinvar
analyze_variants(inPath, "variants.annot.filtered.garvan.no_clinvar.txt", "vars.garvan.no_clinvar.rrpat.txt", "top_vars.hex.no_clinvar.txt", "hex")

## no pathogenic clinvar, no functional effect cutoff
analyze_variants(inPath, "variants.annot.filtered.garvan.no_clinvar.no_fe.txt", "vars.garvan.no_clinvar.no_fe.rrpat.txt", "top_vars.hex.no_clinvar.no_fe.txt", "hex")

##----------------------------------------------------------------------------------------------------------------
## Jansen: 1146 cases and 481 controls
##----------------------------------------------------------------------------------------------------------------
inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/jansen/association/fisher/'

##---------------
## Jansen cases v. gnomad
## nonsynonymous variants
rrpat_test(inPath, "variants.annot.filtered.gnomad.txt", "vars.rrpat.txt")
analyze_variants(inPath, "variants.annot.filtered.gnomad.txt", "vars.rrpat.txt", "top_vars.gnomad.txt", "gnomad")

## no pathogenic clinvar
rrpat_test(inPath, "variants.annot.filtered.gnomad.no_clinvar.txt", "vars.no_clinvar.rrpat.txt")
analyze_variants(inPath, "variants.annot.filtered.gnomad.no_clinvar.txt", "vars.no_clinvar.rrpat.txt", "top_vars.gnomad.no_clinvar.txt", "gnomad")

## no functional effect cutoff
rrpat_test(inPath, "variants.annot.filtered.gnomad.no_fe.txt", "vars.no_fe.rrpat.txt")
analyze_variants(inPath, "variants.annot.filtered.gnomad.no_fe.txt", "vars.no_fe.rrpat.txt", "top_vars.gnomad.no_fe.txt", "gnomad")

## no pathogenic clinvar, no functional effect cutoff
rrpat_test(inPath, "variants.annot.filtered.gnomad.no_clinvar.no_fe.txt", "vars.no_clinvar.no_fe.rrpat.txt")
analyze_variants(inPath, "variants.annot.filtered.gnomad.no_clinvar.no_fe.txt", "vars.no_clinvar.no_fe.rrpat.txt", "top_vars.gnomad.no_clinvar.no_fe.txt", "gnomad")

## missense only; no clinvar
rrpat_test(inPath, "variants.annot.filtered.gnomad.missense.txt", "vars.missense.rrpat.txt")
analyze_variants(inPath, "variants.annot.filtered.gnomad.missense.txt", "vars.missense.rrpat.txt", "top_vars.gnomad.missense.txt", "gnomad")

## synonymous
rrpat_test(inPath, "variants.annot.filtered.gnomad.synon.txt", "vars.synon.rrpat.txt")
analyze_variants(inPath, "variants.annot.filtered.gnomad.synon.txt", "vars.synon.rrpat.txt", "top_synon.vars.gnomad.txt", "gnomad")

##---------------
## Jansen cases v. internal controls (using gnomad filtered lists)
## nonsynonymous variants
analyze_variants(inPath, "variants.annot.filtered.gnomad.txt", "vars.rrpat.txt", "top_vars.controls.txt", "controls")

## no pathogenic clinvar
analyze_variants(inPath, "variants.annot.filtered.gnomad.no_clinvar.txt", "vars.no_clinvar.rrpat.txt", "top_vars.controls.no_clinvar.txt", "controls")

## no functional effect cutoff
analyze_variants(inPath, "variants.annot.filtered.gnomad.no_fe.txt", "vars.no_fe.rrpat.txt", "top_vars.controls.no_fe.txt", "controls")

## no pathogenic clinvar, no functional effect cutoff
analyze_variants(inPath, "variants.annot.filtered.gnomad.no_clinvar.no_fe.txt", "vars.no_clinvar.no_fe.rrpat.txt", "top_vars.controls.no_clinvar.no_fe.txt", "controls")

## missense only; no clinvar
analyze_variants(inPath, "variants.annot.filtered.gnomad.missense.txt", "vars.missense.rrpat.txt", "top_vars.controls.missense.txt", "controls")

## synonymous
analyze_variants(inPath, "variants.annot.filtered.gnomad.synon.txt", "vars.synon.rrpat.txt", "top_synon.vars.controls.txt", "controls")

##---------------
## Jansen cases v. MGRB controls
analyze_variants(inPath, "variants.annot.filtered.garvan.txt", "vars.rrpat.txt", "top_vars.garvan.txt", "mgrb")
analyze_genes(inPath, "genes.annot.filtered.garvan.txt", "top_genes.garvan.txt", "mgrb")

## no pathogenic clinvar
analyze_variants(inPath, "variants.annot.filtered.garvan.no_clinvar.txt", "vars.no_clinvar.rrpat.txt", "top_vars.garvan.no_clinvar.txt", "mgrb")
analyze_genes(inPath, "genes.annot.filtered.garvan.no_clinvar.txt", "top_genes.garvan.no_clinvar.txt", "mgrb")

## no functional effect cutoff
analyze_variants(inPath, "variants.annot.filtered.garvan.no_fe.txt", "vars.no_fe.rrpat.txt", "top_vars.garvan.no_fe.txt", "mgrb")
analyze_genes(inPath, "genes.annot.filtered.garvan.no_fe.txt", "top_genes.garvan.no_fe.txt", "mgrb")

## no clinvar, no functional effect cutoff
analyze_variants(inPath, "variants.annot.filtered.garvan.no_clinvar.no_fe.txt", "vars.no_clinvar.no_fe.rrpat.txt", "top_vars.garvan.no_clinvar.no_fe.txt", "mgrb")
analyze_genes(inPath, "genes.annot.filtered.garvan.no_clinvar.no_fe.txt", "top_genes.garvan.no_clinvar.no_fe.txt", "mgrb")

## missense only; no clinvar
analyze_variants(inPath, "variants.annot.filtered.garvan.missense.txt", "vars.missense.rrpat.txt", "top_vars.garvan.missense.txt", "mgrb")
analyze_genes(inPath, "genes.annot.filtered.garvan.missense.txt", "top_genes.garvan.missense.txt", "mgrb")

## synonymous
analyze_variants(inPath, "variants.annot.filtered.garvan.synon.txt", "vars.synon.rrpat.txt", "top_synon.vars.garvan.txt", "mgrb")

##----------------------------------------------------------------------------------------------------------------
## Replication: test top hits from PDseq cases v. gnomad in Jansen v. MGRB or Jansen v. internal controls
##----------------------------------------------------------------------------------------------------------------
pdPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/fisher/'
top_variants(inPath, "variants.annot.filtered.garvan.no_fe.txt", paste0(pdPath, "top_vars.gnomad.txt"), "top_vars.garvan.no_fe.tophits.txt", "mgrb")

## top genes based on variant level test and gene-based burden test
##---------------------------------
## jansen cases v. MGRB
# top_genes(in_path, in_test, in_top, out_file, controls)
top_genes(inPath, "genes.annot.filtered.garvan.txt", paste0(pdPath, "top_vars.gnomad.txt"), "top_vars.garvan.top_genes.txt", "mgrb")
top_genes(inPath, "genes.annot.filtered.garvan.txt", paste0(pdPath, "top_genes.gnomad.txt"), "top_genes.garvan.top_genes.txt", "mgrb")

## no functional effect cutoff
top_genes(inPath, "genes.annot.filtered.garvan.no_fe.txt", paste0(pdPath, "top_vars.gnomad.no_fe.txt"), "top_vars.garvan.no_fe.top_genes.txt", "mgrb")
top_genes(inPath, "genes.annot.filtered.garvan.no_fe.txt", paste0(pdPath, "top_genes.gnomad.no_fe.txt"), "top_genes.garvan.no_fe.top_genes.txt", "mgrb")

## no clinvar; best to keep for gene-based analysis
#top_genes(inPath, "genes.annot.filtered.garvan.no_clinvar.txt", paste0(pdPath, "top_vars.gnomad.no_clinvar.txt"), "top_vars.garvan.no_clinvar.top_genes.txt", "mgrb")
#top_genes(inPath, "genes.annot.filtered.garvan.no_clinvar.txt", paste0(pdPath, "top_genes.gnomad.no_clinvar.txt"), "top_genes.garvan.no_clinvar.top_genes.txt", "mgrb")

##---------------------------------
## test top hits from PDseq cases v. gnomad in Jansen cases v. Jansen controls
top_genes(inPath, "genes.annot.filtered.garvan.txt", paste0(pdPath, "top_vars.garvan.txt"), "top_vars.controls.top_genes.txt", "controls")
top_genes(inPath, "genes.annot.filtered.garvan.txt", paste0(pdPath, "top_genes.garvan.txt"), "top_genes.controls.top_genes.txt", "controls")

## no functional effect cutoff
top_genes(inPath, "genes.annot.filtered.garvan.no_fe.txt", paste0(pdPath, "top_vars.garvan.no_fe.txt"), "top_vars.controls.no_fe.top_genes.txt", "controls")
top_genes(inPath, "genes.annot.filtered.garvan.no_fe.txt", paste0(pdPath, "top_genes.garvan.no_fe.txt"), "top_genes.controls.no_fe.top_genes.txt", "controls")

## no clinvar
top_genes(inPath, "genes.annot.filtered.garvan.no_clinvar.txt", paste0(pdPath, "top_vars.garvan.no_clinvar.txt"), "top_vars.controls.no_clinvar.top_genes.txt", "controls")
top_genes(inPath, "genes.annot.filtered.garvan.no_clinvar.txt", paste0(pdPath, "top_vars.garvan.no_clinvar.txt"), "top_genes.controls.no_clinvar.top_genes.txt", "controls")

##-------------------
## OR: lof v. synon
#lof<-read.table(paste0(inPath, "top_genes.gnomad.txt"), header=T)
#syn<-read.table(paste0(inPath, "synon.genes.gnomad.txt"), header=T)

lof<-read.table(paste0(inPath, "top_genes.garvan.txt"), header=T)
syn<-read.table(paste0(inPath, "synon.genes.garvan.txt"), header=T)

lof<-lof[,c("gene", "odds_ratio")]
syn<-syn[,c("gene", "odds_ratio")]

ors<-merge(lof, syn, by="gene")
colnames(ors)<-c("gene","lof","synon")

plot(log10(ors$lof), log10(ors$synon))

###########
## expect enrichment of mutations in toxicity suppressors in cases
## enrichment of mutations in enhancers in controls
yeast.mod<-read.table(paste0(inPath, "yeast.homologs.info"))
colnames(yeast.mod)<-c("gene", "mod", "strength")

