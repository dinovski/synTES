#!/usr/bin/env Rscript

library(tools)

#' FDR adjustment for non-uniform p-values
#' This test is based on the discrete FDR correction described in the following paper:
#'
#'
#'    Weghorn, Donate, and Shamil Sunyaev. "Bayesian inference of negative and positive selection in human cancers." 
#'    Nature genetics 49.12 (2017): 1785-1788.
#'    
#' Author: Sumaiya Nazeen
#'
#' @param infile: tab-separated file with case control counts and raw p-values
#' @param num_sim: number of simulation iterations to run
#' @param outfile: tab-separated file with original columns plus the adjusted p-values
#' @return adjusted p-values in outfile

## n=num sim, k=num cases, p=probability
rcond.binom <- function(k,n,p){
  probs <- dbinom(1:n,n,p)/(1-p)
  sample(1:n,k,replace = TRUE,prob = probs)
}

## total variant count in cases, in controls, cases and controls with variant, 1*(case_counts/control_counts)/(total_cases + total+controls), simulations
calc_sim_p <- function(ncase, ncontrol, totsuccess, p, Nsim){
	sim_case <- rcond.binom(Nsim,ncase,p) ## simulate total cases for each permutation
 	sim_control <- max(1,totsuccess-sim_case) #?
 	not_case <- ncase - sim_case
 	not_control <- ncontrol - sim_control
 	sim_dat <- as.matrix(cbind(sim_case,not_case,sim_control,not_control))
 	sim_p <- apply(sim_dat,1,function(x) fisher.test(matrix(x,nrow=2),alternative="greater")$p.value) ## fisher test for each permutation of case status
 	sim_dat <- as.matrix(cbind(sim_dat,sim_p))
 	return(mean(sim_dat[,"sim_p"])) ## mean pvalue across all permutations
}

args = commandArgs(trailingOnly=TRUE)

if (length(args)<3) {
	stop("Insufficient arguments.
	Required parameters: 
	in_file
	num_sim
	out_file"
	, call.=FALSE)
} else {
	in_file <- args[1]
	dat <- read.table(in_file,sep='\t',header=T, check.names = FALSE)
	
	dfu <- dat[,c("GENE", "c_cases", "n_cases", "c_mgrb", "n_mgrb", "fe.p")]
	
	df <- dfu[order(dfu$fe.p),]
	Ntests = dim(df)[1] ## num genes
	df_p <- rep(0,Ntests)
	df_q <- rep(0,Ntests)
	df_qadj <- rep(0,Ntests)
	
	Nsim <- as.integer(args[2])
	## mean p value for each gene over Nsim
	for (i in seq_along(1:length(df_p))){
		df_p[i] = calc_sim_p(df[i,"n_cases"], df[i,"n_mgrb"], df[i,"c_cases"]+df[i,"c_mgrb"], 1.0*(df[i,"c_cases"]+df[i,"c_mgrb"])/(df[i,"n_cases"]+df[i,"n_mgrb"]), Nsim)
	}
	
	## adjust pval for each gene
	for (i in seq_along(1:Ntests)){
		obs_p <- df[i,"fe.p"]
		cump <- obs_p + sum(df_p[which(df_p<obs_p)]) ## sim pvals < observed p
		df_q[i] <- cump * Ntests/i
	}
	
	for(i in seq_along(1:Ntests)){
		df_qadj[i] = min(1,df_q[i:Ntests])
	}
	
	df["sim_p"] <- df_p
	df["qval"] <- df_q
	df["adjusted-pval"] <- df_qadj
	
	out_file <- args[3]
	write.table(df,out_file, sep='\t', quote=FALSE, row.names=FALSE)
}

