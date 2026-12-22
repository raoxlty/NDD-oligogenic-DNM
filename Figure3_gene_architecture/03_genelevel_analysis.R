############################################################
# Figure 2B-C: gene-level architecture in ASD and DD
# Analysis only: consensus composition + LOEUF + Missense Z
############################################################

rm(list=ls())
library(data.table); library(readxl); library(dplyr); library(stringr); library(parallel)

############################################################
# 0. Paths / resources
############################################################

sfari_file <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "01_base_file/high_confidence_gene_sfari_clinGen.xlsx")
ddg2p_file <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "01_base_file/G2P_DD_2026-09-23.csv")
gnomad_cache_file <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/figure2_latest/50_gene_2plus_bias/gene_properties/gnomAD_constraint_permutation/gnomAD_constraint_analysis_cache.rds")
asd_bank <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/figure2_latest/30_permutation_bank_cohort_fixed/ASD")
dd_bank  <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/figure2_latest/30_permutation_bank_cohort_fixed/DD")
outdir <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/figure2_latest/60_genelevel_BC")
dir.create(outdir,showWarnings=FALSE,recursive=TRUE)

N_CORE <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK",unset="16"))); if(is.na(N_CORE) || N_CORE<1) N_CORE <- 16L
cat("Using",N_CORE,"cores\n")

############################################################
# 1. Consensus gene sets
############################################################

sfari <- read_xlsx(sfari_file,sheet="SFARI-Gene_genes_07-12-2026rele")
ddg2p <- fread(ddg2p_file,data.table=FALSE,check.names=FALSE)

asd_consensus <- sfari %>% filter(gene_score==1) %>% distinct(gene_symbol) %>% pull(gene_symbol) %>% toupper() %>% unique()
dd_consensus <- ddg2p %>% filter(str_detect(tolower(`allelic requirement`),"^monoallelic"),tolower(confidence)%in%c("definitive","strong")) %>% distinct(`gene symbol`) %>% pull(`gene symbol`) %>% toupper() %>% unique()
cat("ASD consensus:",length(asd_consensus)," DD consensus:",length(dd_consensus),"\n")

############################################################
# 2. Helpers
############################################################

empirical_two <- function(x,obs){
  x <- x[is.finite(x)]; pg <- (1+sum(x>=obs))/(length(x)+1); pl <- (1+sum(x<=obs))/(length(x)+1)
  min(1,2*min(pg,pl))
}

analyze_consensus <- function(bank_dir,prefix,gene_set){
  meta <- readRDS(file.path(bank_dir,paste0(prefix,"_metadata.rds")))
  edges <- as.data.frame(meta$edge_table); gene_map <- as.data.frame(meta$gene_map)
  flag <- gene_map$gene_symbol %in% toupper(gene_set); obs_flag <- edges$gene %in% toupper(gene_set)
  idx1 <- which(edges$hit_group=="1-hit"); idx2 <- which(edges$hit_group=="2+ hit")
  obs1 <- mean(obs_flag[idx1]); obs2 <- mean(obs_flag[idx2]); obsd <- obs2-obs1

  files <- sort(list.files(bank_dir,pattern=paste0("^",prefix,"_perm_[0-9]+_[0-9]+\\.rds$"),full.names=TRUE))
  if(length(files)==0) stop("No permutation chunks: ",bank_dir)
  ncore <- min(N_CORE,length(files)); cat(prefix,":",length(files),"chunks using",ncore,"cores\n")

  one_chunk <- function(f){
    M <- readRDS(f); nr <- nrow(M)
    C1 <- matrix(flag[M[,idx1,drop=FALSE]],nrow=nr,ncol=length(idx1)); C2 <- matrix(flag[M[,idx2,drop=FALSE]],nrow=nr,ncol=length(idx2))
    v1 <- rowMeans(C1); v2 <- rowMeans(C2); rm(M,C1,C2)
    data.frame(v1=v1,v2=v2,diff=v2-v1)
  }

  t0 <- Sys.time()
  chunks <- if(.Platform$OS.type=="unix" && ncore>1) mclapply(files,one_chunk,mc.cores=ncore,mc.preschedule=FALSE) else lapply(files,one_chunk)
  perm <- rbindlist(chunks,use.names=TRUE); rm(chunks); gc(FALSE)
  if(!is.null(meta$nperm)) stopifnot(nrow(perm)==meta$nperm)
  cat(prefix,"finished in",round(as.numeric(difftime(Sys.time(),t0,units="mins")),2),"min\n")

  res <- data.frame(disorder=prefix,metric="Consensus gene",metric_type="proportion",N_1hit=length(idx1),N_2plus=length(idx2),
                    observed_1hit=obs1,observed_2plus=obs2,observed_diff=obsd,
                    null_diff_mean=mean(perm$diff),null_diff_median=median(perm$diff),
                    null_diff_L95=quantile(perm$diff,.025),null_diff_U95=quantile(perm$diff,.975),
                    P_empirical=empirical_two(perm$diff,obsd),stringsAsFactors=FALSE)
  list(result=res,perm=list(v1=perm$v1,v2=perm$v2,diff=perm$diff))
}

############################################################
# 3. Consensus: read 100k bank once, then cache results
############################################################

cons_cache_file <- file.path(outdir,"Figure2_consensus_permutation_cache.rds")
if(file.exists(cons_cache_file)){
  cat("Existing consensus cache found; skip permutation-bank reading.\n")
  cons_cache <- readRDS(cons_cache_file)
  if(!identical(sort(cons_cache$ASD_consensus),sort(asd_consensus)) || !identical(sort(cons_cache$DD_consensus),sort(dd_consensus))) stop("Consensus definitions changed. Delete Figure2_consensus_permutation_cache.rds and rerun.")
} else {
  asd_cons <- analyze_consensus(asd_bank,"ASD",asd_consensus)
  dd_cons  <- analyze_consensus(dd_bank,"DD",dd_consensus)
  cons_cache <- list(ASD=asd_cons,DD=dd_cons,ASD_consensus=asd_consensus,DD_consensus=dd_consensus)
  saveRDS(cons_cache,cons_cache_file,compress=FALSE)
}
cons_results <- bind_rows(cons_cache$ASD$result,cons_cache$DD$result)

############################################################
# 4. LOEUF / Missense Z: use existing gnomAD cache, no bank reread
############################################################

if(!file.exists(gnomad_cache_file)) stop("Cannot find gnomAD cache: ",gnomad_cache_file)
gcache <- readRDS(gnomad_cache_file)
if(!all(c("results","observed","ASD","DD") %in% names(gcache))) stop("Unexpected gnomAD cache structure")

extract_constraint <- function(disorder,metric){
  disorder_name <- disorder; metric_name <- metric
  r <- gcache$results %>% filter(.data$disorder==.env$disorder_name,.data$metric==.env$metric_name)
  if(nrow(r)!=1) stop("Cannot uniquely find ",disorder_name," / ",metric_name," in gnomAD cache")
  x <- gcache[[disorder_name]]$perm[[metric_name]]$diff
  source_fdr <- if("FDR_BH" %in% names(r)) r$FDR_BH else NA_real_
  data.frame(disorder=disorder_name,metric=metric_name,metric_type="continuous",N_1hit=r$N_1hit,N_2plus=r$N_2plus,
             observed_1hit=r$observed_1hit,observed_2plus=r$observed_2plus,observed_diff=r$observed_diff,
             null_diff_mean=mean(x,na.rm=TRUE),null_diff_median=median(x,na.rm=TRUE),
             null_diff_L95=quantile(x,.025,na.rm=TRUE),null_diff_U95=quantile(x,.975,na.rm=TRUE),
             P_empirical=empirical_two(x,r$observed_diff),FDR_source=source_fdr,stringsAsFactors=FALSE)
}

constraint_results <- bind_rows(extract_constraint("ASD","LOEUF"),extract_constraint("ASD","Missense Z"),
                                extract_constraint("DD","LOEUF"),extract_constraint("DD","Missense Z"))

############################################################
# 5. One merged result table
############################################################

cons_results$FDR_source <- NA_real_
results <- bind_rows(cons_results,constraint_results) %>%
  mutate(metric=factor(metric,levels=c("Consensus gene","LOEUF","Missense Z"))) %>%
  arrange(disorder,metric) %>% group_by(disorder) %>% mutate(FDR_BH_main3=p.adjust(P_empirical,method="BH")) %>% ungroup() %>%
  mutate(metric=as.character(metric),comparison="2+ minus 1-hit",
         statistical_unit="person-gene hit",
         interpretation=case_when(
           metric=="Consensus gene" & observed_diff>0 ~ "Higher consensus-gene proportion in 2+",
           metric=="Consensus gene" & observed_diff<0 ~ "Lower consensus-gene proportion in 2+",
           metric=="LOEUF" & observed_diff>0 ~ "Higher LOEUF in 2+ (weaker LoF constraint)",
           metric=="LOEUF" & observed_diff<0 ~ "Lower LOEUF in 2+ (stronger LoF constraint)",
           metric=="Missense Z" & observed_diff>0 ~ "Higher MisZ in 2+ (stronger missense constraint)",
           metric=="Missense Z" & observed_diff<0 ~ "Lower MisZ in 2+ (weaker missense constraint)",
           TRUE ~ "No directional difference"))

fwrite(results,file.path(outdir,"Figure2_genelevel_results.csv"))

# Minimal observed values needed for violin plots only
plot_obs <- gcache$observed %>% select(disorder,hit_group,LOEUF,MisZ) %>% mutate(disorder=as.character(disorder),hit_group=as.character(hit_group))
saveRDS(plot_obs,file.path(outdir,"Figure2_genelevel_plotdata.rds"),compress=FALSE)

cat("\nFinal results:\n")
print(results %>% select(disorder,metric,N_1hit,N_2plus,observed_1hit,observed_2plus,observed_diff,P_empirical,FDR_BH_main3,FDR_source,interpretation),n=Inf)
cat("\nDone. Output:",outdir,"\n")
