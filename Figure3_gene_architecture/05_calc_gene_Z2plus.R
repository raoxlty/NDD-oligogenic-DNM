############################################################
# 01. 计算每个基因的 Z2+ 评分
# 复用现有 100k cohort-fixed permutation bank
############################################################

rm(list=ls())
suppressPackageStartupMessages({library(dplyr); library(parallel)})

base_dir <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture")
bank_root <- file.path(base_dir,"figure2_latest","30_permutation_bank_cohort_fixed")
outdir <- file.path(base_dir,"01_gene_level","Z2plus_results")
dir.create(outdir,showWarnings=FALSE,recursive=TRUE)

N_CORE <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK",unset="24"))
cat("Cores:",N_CORE,"\n")

count_gene_2plus <- function(M,idx2,n_gene){
  X <- M[,idx2,drop=FALSE]; nr <- nrow(X)
  key <- rep.int(seq_len(nr),times=ncol(X)) + (as.vector(X)-1L)*nr
  matrix(tabulate(key,nbins=nr*n_gene),nrow=nr,ncol=n_gene)
}

run_parallel <- function(X,FUN,ncore){
  if(.Platform$OS.type=="unix" && ncore>1) mclapply(X,FUN,mc.cores=ncore,mc.preschedule=FALSE) else lapply(X,FUN)
}

calc_one <- function(prefix){
  bank_dir <- file.path(bank_root,prefix)
  meta <- readRDS(file.path(bank_dir,paste0(prefix,"_metadata.rds")))
  edges <- meta$edge_table; gene_map <- meta$gene_map; gene_code <- meta$original_gene_code
  if(!identical(edges$gene,gene_map$gene_symbol[gene_code])) stop(prefix,": gene map mismatch")

  n_gene <- nrow(gene_map); idx1 <- which(edges$hit_group=="1-hit"); idx2 <- which(edges$hit_group=="2+ hit")
  obs1 <- tabulate(gene_code[idx1],nbins=n_gene); obs2 <- tabulate(gene_code[idx2],nbins=n_gene); total_hits <- obs1+obs2
  files <- sort(list.files(bank_dir,pattern=paste0("^",prefix,"_perm_[0-9]+_[0-9]+\\.rds$"),full.names=TRUE))
  if(length(files)==0) stop(prefix,": no permutation chunks found")
  cat("\n",prefix,": genes=",n_gene,", 1-hit slots=",length(idx1),", 2+ slots=",length(idx2),", chunks=",length(files),"\n",sep="")

  pass1 <- function(f){
    M <- readRDS(f); C <- count_gene_2plus(M,idx2,n_gene)
    list(n=nrow(M),sum=colSums(C),sumsq=colSums(C^2))
  }
  p1 <- run_parallel(files,pass1,N_CORE)
  nperm <- sum(vapply(p1,`[[`,numeric(1),"n"))
  sum2 <- Reduce(`+`,lapply(p1,`[[`,"sum")); sumsq2 <- Reduce(`+`,lapply(p1,`[[`,"sumsq"))
  expected2 <- sum2/nperm
  var2 <- (sumsq2-sum2^2/nperm)/(nperm-1); var2[var2<0 & var2>-1e-10] <- 0
  sd2 <- sqrt(var2); Z2 <- ifelse(sd2>0,(obs2-expected2)/sd2,NA_real_)
  rm(p1); gc(FALSE)

  pass2 <- function(f){
    M <- readRDS(f); C <- count_gene_2plus(M,idx2,n_gene); nr <- nrow(C)
    obs_mat <- matrix(obs2,nrow=nr,ncol=n_gene,byrow=TRUE)
    dev_obs <- matrix(abs(obs2-expected2),nrow=nr,ncol=n_gene,byrow=TRUE)
    list(greater=colSums(C>=obs_mat),less=colSums(C<=obs_mat),
         two=colSums(abs(sweep(C,2,expected2,"-"))>=dev_obs))
  }
  p2 <- run_parallel(files,pass2,N_CORE)
  ng <- Reduce(`+`,lapply(p2,`[[`,"greater")); nl <- Reduce(`+`,lapply(p2,`[[`,"less")); nt <- Reduce(`+`,lapply(p2,`[[`,"two"))
  rm(p2); gc(FALSE)

  result <- tibble(disorder=prefix,gene=gene_map$gene_symbol,total_hits=total_hits,observed_1hit=obs1,observed_2plus=obs2,
                   observed_prop_2plus=obs2/total_hits,expected_2plus=expected2,expected_prop_2plus=expected2/total_hits,
                   excess_2plus=obs2-expected2,SD_perm_2plus=sd2,Z_2plus=Z2,
                   P_greater=(1+ng)/(nperm+1),P_less=(1+nl)/(nperm+1),P_two=(1+nt)/(nperm+1),
                   n_permutations=nperm) %>%
    mutate(FDR_greater=p.adjust(P_greater,"BH"),FDR_two=p.adjust(P_two,"BH"),
           direction=case_when(excess_2plus>0~"2+ side",excess_2plus<0~"1-hit side",TRUE~"No deviation"))

  cat(prefix," QC: observed 2+=",sum(obs2),"; expected 2+=",sum(expected2),
      "; sum excess=",signif(sum(obs2-expected2),4),"; finite Z=",sum(is.finite(Z2)),"\n",sep="")
  result
}

result <- bind_rows(calc_one("ASD"),calc_one("DD"))
write.csv(result,file.path(outdir,"01_gene_Z2plus.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(outdir,"01_sessionInfo.txt"))
cat("\nSaved:",file.path(outdir,"01_gene_Z2plus.csv"),"\n")
