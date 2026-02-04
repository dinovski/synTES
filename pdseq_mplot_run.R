## plot unadjusted with bonferroni + FDR thresholds and adjusted with FDR threshold
scriptsPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/dina_scripts/'
source(paste0(scriptsPath, 'pdseq_mplot_variants.R')) #variants (allele count based: Fisher or Cochran)
source(paste0(scriptsPath, 'pdseq_mplot_cast.R')) #variants (sample count based)
source(paste0(scriptsPath, 'pdseq_mplot_genes.R')) #skato or cast

inPath='~/Dropbox/WI/AD_PD/CURRENT_FILES/RESULTS_2021/association/MGRB/'

## p_threshold is the adjusted p value threshold; bonferroni is hard coded as 0.05

##---------
## variant level
mPlot_variants(paste0(inPath, "fisher/top_vars.fe.garvan.no_fe.sim10000.txt"), "adjusted-pval", 0.1)
mPlot_variants('~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/fisher/top_vars.fe.garvan.vep_mod_high.txt', "bh", 0.1)

#mPlot_variants(paste0(inPath, "fisher/top_vars.fe.garvan.sim10000.txt"), "adjusted-pval", 0.1)
#mPlot_variants(paste0(inPath, "fisher/top_vars.fe.garvan.no_clinvar.sim10000.txt"), "adjusted-pval", 0.1)

## gnomAD NFE non-neuro
mPlot_variants('~/Dropbox/WI/AD_PD/CURRENT_FILES/ALL_COHORTS/joint_calling/association/shared_variants/fisher/top_vars.gnomad.no_fe.txt', "bonf", 0.05)

##---------
## gene level

## CAST (individual counts)
#mPlot_genes(paste0(inPath, "/cast/cast_nonsynon_genes.txt"), "p.bh", 0.05)
#mPlot_genes(paste0(inPath, "/cast/cast_nonsynon_genes_qadj.txt"), "adj_pval", 0.05)
#mPlot_genes(paste0(inPath, "/shared_variants/cast/cast_nonsynon_fe_genes_qadj.txt"), "adj_pval", 0.05)
#mPlot_genes(paste0(inPath, "/shared_variants/cast/cast_nonsynon_no_clinvar_genes_qadj.txt"), "adj_pval", 0.05)
#mPlot_genes(paste0(inPath, "/shared_variants/cast/cast_missense_genes_qadj.txt"), "adj_pval", 0.05)
#mPlot_genes(paste0(inPath, "/shared_variants/cast/cast_lof_genes_qadj.txt"), "adj_pval", 0.05)

#mPlot_cast(paste0(inPath, "/cast_variants/cast_nonsynon_vars.txt"), "p.bh", 0.1)

## skato
#mPlot_genes(paste0(inPath, "/skato/skato_nonsynon_no_covars.txt"), "p.bonf", 0.05)
mPlot_genes(paste0(inPath, "skato/skato_nonsynon_no_covars.txt"), "p.bh", padj_threshold=0.1)
mPlot_genes(paste0(inPath, "skato/skato_nonsynon_no_covars_qadj.txt"), "adj_pval", 0.1)
mPlot_genes(paste0(inPath, "skato/skato_vep_mod_high_no_covars.txt"), "p.bh", padj_threshold=0.1)
#mPlot_genes(paste0(inPath, "skato/skato_nonsynon_no_clinvar_no_covars_qadj.txt"), "adj_pval", 0.05)
#mPlot_genes(paste0(inPath, "skato/skato_nonsynon_fe_no_covars_qadj.txt"), "adj_pval", 0.05)
#mPlot_genes(paste0(inPath, "skato/skato_missense_no_covars_qadj.txt"), "adj_pval", 0.05)
#mPlot_genes(paste0(inPath, "/shared_variants/skato/skato_lof_no_covars_qadj.txt"), "adj_pval", 0.05)


