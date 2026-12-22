rm(list=ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(ashr)
})

infile <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/01_gene_level/Z2plus_results/01_gene_Z2plus.csv")
outdir <- dirname(infile)

if(!file.exists(infile)) stop("Input file not found: ", infile)

z <- read.csv(infile,check.names=FALSE,stringsAsFactors=FALSE)

need <- c("disorder","gene","total_hits","observed_2plus","expected_2plus","SD_perm_2plus","Z_2plus")
miss <- setdiff(need,names(z))
if(length(miss)>0) stop("Missing columns: ",paste(miss,collapse=", "))
if(!all(c("ASD","DD") %in% unique(z$disorder))) stop("disorder must contain ASD and DD")

cat("Input rows:",nrow(z),"\n")
cat("ASD rows:",sum(z$disorder=="ASD"),"\n")
cat("DD rows:",sum(z$disorder=="DD"),"\n")

shrink_one <- function(df,dis){
  x <- df %>% filter(disorder==dis) %>% mutate(delta_2plus=(observed_2plus-expected_2plus)/total_hits,se_delta=SD_perm_2plus/total_hits)
  
  ok <- is.finite(x$delta_2plus) & is.finite(x$se_delta) & x$se_delta>0
  if(sum(ok)<50) stop(dis,": too few valid genes for shrinkage")
  
  cat("\nRunning continuous shrinkage for ",dis," (",sum(ok)," genes)...\n",sep="")
  
  fit <- ashr::ash(betahat=x$delta_2plus[ok],sebetahat=x$se_delta[ok],mixcompdist="normal",method="shrink")
  
  x$S_2plus <- NA_real_
  x$S_2plus_psd <- NA_real_
  x$shrink_factor <- NA_real_
  
  x$S_2plus[ok] <- ashr::get_pm(fit)
  x$S_2plus_psd[ok] <- ashr::get_psd(fit)
  
  nz <- ok & abs(x$delta_2plus)>1e-15
  x$shrink_factor[nz] <- x$S_2plus[nz]/x$delta_2plus[nz]
  
  x$S_2plus_std <- NA_real_
  ii <- is.finite(x$S_2plus)
  if(sum(ii)>1 && sd(x$S_2plus[ii])>0) x$S_2plus_std[ii] <- as.numeric(scale(x$S_2plus[ii]))
  
  list(data=x,fit=fit)
}

asd_res <- shrink_one(z,"ASD")
dd_res <- shrink_one(z,"DD")

asd <- asd_res$data
dd <- dd_res$data
fit_asd <- asd_res$fit
fit_dd <- dd_res$fit

res <- bind_rows(asd,dd)

qc <- res %>% filter(is.finite(S_2plus)) %>% group_by(disorder) %>% summarise(
  n_genes=n(),
  n_unique_raw_delta=n_distinct(delta_2plus),
  n_unique_S2=n_distinct(S_2plus),
  min_raw_delta=min(delta_2plus),
  max_raw_delta=max(delta_2plus),
  min_S2=min(S_2plus),
  max_S2=max(S_2plus),
  sd_S2=sd(S_2plus),
  prop_exact_zero_S2=mean(S_2plus==0),
  spearman_raw_vs_S2=cor(delta_2plus,S_2plus,method="spearman"),
  median_abs_raw=median(abs(delta_2plus)),
  median_abs_S2=median(abs(S_2plus)),
  median_shrink_factor=median(shrink_factor[is.finite(shrink_factor)],na.rm=TRUE),
  .groups="drop"
)

qc_hits <- res %>% filter(is.finite(S_2plus),is.finite(delta_2plus)) %>% mutate(
  hit_group=case_when(total_hits==1~"1",total_hits==2~"2",total_hits==3~"3",total_hits>=4~"4+")
) %>% group_by(disorder,hit_group) %>% summarise(
  n_genes=n(),
  median_abs_raw=median(abs(delta_2plus)),
  median_abs_S2=median(abs(S_2plus)),
  median_abs_shrink_ratio=median(abs(S_2plus)/pmax(abs(delta_2plus),1e-15)),
  .groups="drop"
)

outfile <- file.path(outdir,"01_gene_Z2plus_with_continuous_shrinkage.csv")
write.csv(res,outfile,row.names=FALSE)
write.csv(qc,file.path(outdir,"01_gene_Z2plus_continuous_shrinkage_QC.csv"),row.names=FALSE)
write.csv(qc_hits,file.path(outdir,"01_gene_Z2plus_continuous_shrinkage_QC_by_hits.csv"),row.names=FALSE)

saveRDS(
  list(results=res,qc=qc,qc_by_hits=qc_hits,ash_fit=list(ASD=fit_asd,DD=fit_dd),
       method=list(effect="(observed_2plus-expected_2plus)/total_hits",
                   se="SD_perm_2plus/total_hits",
                   shrinkage="ashr continuous mixture-of-normals",
                   ash_method="shrink",
                   ranking_metric="posterior mean S_2plus")),
  file.path(outdir,"01_gene_Z2plus_continuous_shrinkage_cache.rds"),
  compress="gzip"
)

cat("\n===== QC =====\n")
print(qc)

cat("\n===== QC by total_hits =====\n")
print(qc_hits)

cat("\nSaved:\n")
cat(outfile,"\n")
cat(file.path(outdir,"01_gene_Z2plus_continuous_shrinkage_QC.csv"),"\n")
cat(file.path(outdir,"01_gene_Z2plus_continuous_shrinkage_QC_by_hits.csv"),"\n")
cat(file.path(outdir,"01_gene_Z2plus_continuous_shrinkage_cache.rds"),"\n")
