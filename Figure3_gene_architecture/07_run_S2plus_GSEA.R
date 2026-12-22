############################################################
# 05. S2+ preranked GSEA
# Primary ranking: empirical-Bayes shrunken S_2plus
# Sensitivity: total_hits >=2 / >=3
############################################################

rm(list=ls())
suppressPackageStartupMessages({library(dplyr); library(fgsea)})

# ---------- paths ----------
zfile <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/01_gene_level/Z2plus_results/01_gene_Z2plus_with_continuous_shrinkage.csv")
outdir <- dirname(zfile)

reactome_gmt <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "reference/c2.cp.reactome.v2025.1.Hs.symbols.gmt")
gobp_gmt <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "reference/c5.go.bp.v2025.1.Hs.symbols.gmt")

N_CORE <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK",unset="1"))
set.seed(20260924)

# ---------- read ----------
z <- read.csv(zfile,check.names=FALSE)
need <- c("disorder","gene","total_hits","S_2plus")
if(!all(need %in% names(z))) stop("Missing columns: ",paste(setdiff(need,names(z)),collapse=", "))

pathways <- list(Reactome=gmtPathways(reactome_gmt),GO_BP=gmtPathways(gobp_gmt))

# ---------- ranking QC ----------
rank_qc <- z %>%
  filter(!is.na(gene),gene!="",is.finite(S_2plus)) %>%
  group_by(disorder) %>%
  summarise(n_genes=n(),n_unique_S=n_distinct(S_2plus),
            min_S=min(S_2plus),max_S=max(S_2plus),
            sd_S=sd(S_2plus),prop_zero=mean(S_2plus==0),.groups="drop") %>%
  mutate(usable=n_unique_S>=20 & is.finite(sd_S) & sd_S>0)

write.csv(rank_qc,file.path(outdir,"05_S2plus_GSEA_rank_QC.csv"),row.names=FALSE)
print(rank_qc)

# ---------- make rank ----------
make_rank <- function(df,min_hits=NA_real_){
  x <- df %>% filter(is.finite(S_2plus),!is.na(gene),gene!="")
  if(is.finite(min_hits)) x <- x %>% filter(total_hits>=min_hits)
  x <- x %>% arrange(desc(S_2plus)) %>% distinct(gene,.keep_all=TRUE)

  if(nrow(x)<100) stop("Too few ranked genes: ",nrow(x))
  if(n_distinct(x$S_2plus)<20 || sd(x$S_2plus)==0) return(NULL)

  stats <- x$S_2plus
  names(stats) <- x$gene
  sort(stats,decreasing=TRUE)
}

# ---------- GSEA ----------
run_one <- function(dis,db,pathway_list,analysis_set,min_hits){
  x <- z %>% filter(.data$disorder==.env$dis)
  stats <- make_rank(x,min_hits)

  if(is.null(stats)){
    message("SKIP ",dis," / ",db," / ",analysis_set,
            ": S_2plus has insufficient variation for preranked GSEA.")
    return(NULL)
  }

  fg <- fgseaMultilevel(pathways=pathway_list,stats=stats,
                        minSize=10,maxSize=500,eps=0,nproc=N_CORE)

  as.data.frame(fg) %>%
    arrange(padj,pval) %>%
    mutate(disorder=dis,database=db,analysis_set=analysis_set,
           primary=analysis_set=="all_finite",
           ranking_metric="S_2plus",
           n_ranked_genes=length(stats),
           n_unique_scores=n_distinct(stats),
           direction=ifelse(NES>0,"2+ side","1-hit side"),
           leadingEdge=vapply(leadingEdge,paste,collapse=";",FUN.VALUE=character(1))) %>%
    select(disorder,database,analysis_set,primary,ranking_metric,
           n_ranked_genes,n_unique_scores,pathway,size,ES,NES,pval,padj,
           log2err,direction,leadingEdge)
}

sets <- data.frame(analysis_set=c("all_finite","hits_ge2","hits_ge3"),
                   min_hits=c(NA,2,3))

res <- bind_rows(lapply(c("ASD","DD"),function(dis){
  bind_rows(lapply(names(pathways),function(db){
    bind_rows(lapply(seq_len(nrow(sets)),function(i){
      run_one(dis,db,pathways[[db]],sets$analysis_set[i],sets$min_hits[i])
    }))
  }))
}))

if(nrow(res)==0) stop("No GSEA result generated. Check S_2plus ranking QC.")

write.csv(res,file.path(outdir,"05_S2plus_GSEA_results.csv"),row.names=FALSE)

cat("\nPrimary significant pathways (FDR < 0.05):\n")
print(res %>% filter(primary,padj<0.05) %>%
        arrange(disorder,padj) %>%
        select(disorder,database,pathway,size,NES,pval,padj,direction))

cat("\nSaved:\n")
cat(file.path(outdir,"05_S2plus_GSEA_rank_QC.csv"),"\n")
cat(file.path(outdir,"05_S2plus_GSEA_results.csv"),"\n")
