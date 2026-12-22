############################################################
# gnomAD constraint: 1-hit vs 2+ architecture
# 100k cohort-fixed permutation
############################################################

rm(list=ls())
library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
if(!requireNamespace("matrixStats",quietly=TRUE)) stop("Please install matrixStats")

############################################################
# 0. Paths
############################################################

#bank_root <- file.path(root,"30_permutation_bank_cohort_fixed")
#outdir <- file.path(root,"50_gene_2plus_bias","gene_properties","gnomAD_constraint_permutation")
#cache_file <- file.path(outdir,"gnomAD_constraint_analysis_cache.rds")
#dir.create(outdir,showWarnings=FALSE,recursive=TRUE)

root <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/figure2_latest/") 
gnomad_file <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "01_base_file/gnomad.v4.1.1.constraint_metrics.tsv.bgz") 
bank_root <- file.path(root,"30_permutation_bank_cohort_fixed")
outdir <- file.path(root,"50_gene_2plus_bias","gene_properties","gnomAD_constraint_permutation") 
cache_file <- file.path(outdir,"gnomAD_constraint_analysis_cache.rds")
dir.create(outdir,showWarnings=FALSE,recursive=TRUE)


# FALSE: 有cache时直接读取，不重新跑100k permutation
# TRUE : 强制重新计算
RECALCULATE <- FALSE

############################################################
# 1. Helper functions
############################################################

fmt_p <- function(x){
  if(is.na(x)) return("NA")
  if(x<1e-4) "<1e-4" else formatC(x,format="g",digits=3)
}

group_stat <- function(code,prop,idx,type){
  x <- prop[code[idx]]
  if(type=="median") median(x,na.rm=TRUE) else mean(x,na.rm=TRUE)
}

perm_stat <- function(M,prop,idx,type){
  X <- matrix(prop[M[,idx,drop=FALSE]],nrow=nrow(M),ncol=length(idx))
  if(type=="median") matrixStats::rowMedians(X,na.rm=TRUE) else rowMeans(X,na.rm=TRUE)
}

############################################################
# 2. Calculate only if cache does not exist
############################################################

if(RECALCULATE || !file.exists(cache_file)){

  cat("\nNo usable cache: calculating permutation statistics...\n")

  ##########################################################
  # 2.1 gnomAD annotation
  ##########################################################

  keep_cols <- c("gene","canonical","lof.oe_ci.upper","mis.z_score","lof.pLI","syn.z_score")
  gn <- fread(gnomad_file,select=keep_cols)
  canonical_flag <- tolower(as.character(gn$canonical)) %in% c("true","1","yes")

  ann <- gn[canonical_flag,] %>%
    transmute(gene=toupper(gene),LOEUF=as.numeric(`lof.oe_ci.upper`),
              MisZ=as.numeric(`mis.z_score`),pLI=as.numeric(`lof.pLI`),
              SynZ=as.numeric(`syn.z_score`)) %>%
    distinct(gene,.keep_all=TRUE) %>%
    mutate(LOEUF45=ifelse(is.finite(LOEUF),as.numeric(LOEUF<0.45),NA_real_),
           pLI90=ifelse(is.finite(pLI),as.numeric(pLI>=0.9),NA_real_))

  metric_info <- data.frame(
    metric=c("LOEUF","LOEUF < 0.45","Missense Z","pLI >= 0.9","Synonymous Z"),
    property=c("LOEUF","LOEUF45","MisZ","pLI90","SynZ"),
    type=c("median","proportion","median","proportion","median"),
    role=c("Primary","Secondary","Primary","Secondary","Negative control"),
    stringsAsFactors=FALSE
  )

  ##########################################################
  # 2.2 Analyze one disorder
  ##########################################################

  analyze_disorder <- function(disorder){

    cat("\nAnalyzing",disorder,"...\n")
    bank_dir <- file.path(bank_root,disorder)
    meta <- readRDS(file.path(bank_dir,paste0(disorder,"_metadata.rds")))
    gene_map <- as.data.frame(meta$gene_map)
    edges <- as.data.frame(meta$edge_table)
    obs_code <- as.integer(meta$original_gene_code)

    stopifnot(length(obs_code)==nrow(edges))
    idx1 <- which(edges$n_hit==1)
    idx2 <- which(edges$n_hit>=2)

    # Match gnomAD properties to permutation gene codes
    a <- ann[match(toupper(gene_map$gene_symbol),ann$gene),]
    max_code <- max(gene_map$gene_code)

    make_vec <- function(x){
      v <- rep(NA_real_,max_code)
      v[gene_map$gene_code] <- x
      v
    }

    props <- list(LOEUF=make_vec(a$LOEUF),LOEUF45=make_vec(a$LOEUF45),
                  MisZ=make_vec(a$MisZ),pLI90=make_vec(a$pLI90),SynZ=make_vec(a$SynZ))

    # Observed gene-hit data for plotting
    observed <- edges %>%
      mutate(gene_code=obs_code,hit_group=ifelse(n_hit==1,"1-hit","2+ hit")) %>%
      left_join(gene_map %>% select(gene_code,gene_symbol),by="gene_code") %>%
      mutate(gene=toupper(gene_symbol)) %>%
      left_join(ann,by="gene") %>%
      mutate(disorder=disorder)

    # Observed statistics
    obs_stats <- lapply(seq_len(nrow(metric_info)),function(i){
      mi <- metric_info[i,]
      p <- props[[mi$property]]
      v1 <- group_stat(obs_code,p,idx1,mi$type)
      v2 <- group_stat(obs_code,p,idx2,mi$type)
      list(v1=v1,v2=v2,diff=v2-v1,
           n1=sum(is.finite(p[obs_code[idx1]])),
           n2=sum(is.finite(p[obs_code[idx2]])))
    })

    # Permutation files
    files <- sort(list.files(bank_dir,pattern=paste0("^",disorder,"_perm_[0-9]+_[0-9]+\\.rds$"),full.names=TRUE))
    if(length(files)==0) stop("No permutation chunks found: ",bank_dir)

    nperm <- meta$nperm

    # Keep v1, v2 and diff for every permutation
    perm_store <- setNames(lapply(seq_len(nrow(metric_info)),function(i)
      list(v1=numeric(nperm),v2=numeric(nperm),diff=numeric(nperm))),metric_info$metric)

    pos <- 1L
    for(f in files){
      M <- readRDS(f)
      nr <- nrow(M)
      rr <- pos:(pos+nr-1L)

      for(i in seq_len(nrow(metric_info))){
        mi <- metric_info[i,]
        p <- props[[mi$property]]
        s1 <- perm_stat(M,p,idx1,mi$type)
        s2 <- perm_stat(M,p,idx2,mi$type)

        perm_store[[mi$metric]]$v1[rr] <- s1
        perm_store[[mi$metric]]$v2[rr] <- s2
        perm_store[[mi$metric]]$diff[rr] <- s2-s1
      }

      pos <- pos+nr
      rm(M); gc(FALSE)
    }

    stopifnot(pos-1L==nperm)

    ########################################################
    # Summarize permutation results
    ########################################################

    res <- bind_rows(lapply(seq_len(nrow(metric_info)),function(i){

      mi <- metric_info[i,]
      o <- obs_stats[[i]]
      s <- perm_store[[mi$metric]]
      valid <- is.finite(s$diff)
      nvalid <- sum(valid)

      pg <- (1+sum(s$diff[valid]>=o$diff))/(1+nvalid)
      pl <- (1+sum(s$diff[valid]<=o$diff))/(1+nvalid)
      ptwo <- min(1,2*min(pg,pl))
      scale_factor <- if(mi$type=="proportion") 100 else 1

      data.frame(
        disorder=disorder,role=mi$role,metric=mi$metric,type=mi$type,
        N_1hit=o$n1,N_2plus=o$n2,
        observed_1hit=o$v1*scale_factor,
        observed_2plus=o$v2*scale_factor,
        observed_diff=o$diff*scale_factor,
        null_diff_mean=mean(s$diff,na.rm=TRUE)*scale_factor,
        null_diff_median=median(s$diff,na.rm=TRUE)*scale_factor,
        null_diff_L95=quantile(s$diff,.025,na.rm=TRUE)*scale_factor,
        null_diff_U95=quantile(s$diff,.975,na.rm=TRUE)*scale_factor,
        P_empirical=ptwo,stringsAsFactors=FALSE
      )
    }))

    meta_cache <- list(
      gene_map=gene_map,edge_table=edges,original_gene_code=obs_code,
      nperm=nperm,N_1hit_edges=length(idx1),N_2plus_edges=length(idx2)
    )

    list(result=res,observed=observed,perm=perm_store,meta=meta_cache)
  }

  ##########################################################
  # 2.3 ASD + DD
  ##########################################################

  asd_obj <- analyze_disorder("ASD")
  dd_obj <- analyze_disorder("DD")

  results <- bind_rows(asd_obj$result,dd_obj$result) %>%
    group_by(disorder) %>%
    mutate(FDR_BH=p.adjust(P_empirical,method="BH")) %>%
    ungroup()

  obs_all <- bind_rows(asd_obj$observed,dd_obj$observed)

  ##########################################################
  # 2.4 Save immediately after expensive calculation
  ##########################################################

  cache <- list(
    results=results,
    observed=obs_all,
    annotation=ann,
    metric_info=metric_info,
    ASD=list(meta=asd_obj$meta,perm=asd_obj$perm),
    DD=list(meta=dd_obj$meta,perm=dd_obj$perm)
  )

  saveRDS(cache,cache_file,compress=FALSE)
  write.csv(results,file.path(outdir,"gnomAD_constraint_results.csv"),row.names=FALSE)

  cat("\nPermutation analysis finished and cache saved.\n")

} else {

  ##########################################################
  # 3. Fast mode: read one cache only
  ##########################################################

  cat("\nExisting cache found. Skip 100k permutation files.\n")
  cache <- readRDS(cache_file)
  results <- cache$results
  obs_all <- cache$observed
  metric_info <- cache$metric_info

}

############################################################
# 4. Convenience function: get saved null distributions
############################################################

get_perm <- function(disorder,metrics,scale_factor=1){
  x <- cache[[disorder]]$perm
  bind_rows(lapply(metrics,function(m){
    data.frame(metric=m,diff=x[[m]]$diff*scale_factor)
  }))
}

############################################################
# 5. Observed continuous distributions
############################################################

plot_continuous_observed <- function(disorder){

  d <- obs_all %>%
    filter(.data$disorder==.env$disorder) %>%
    select(hit_group,LOEUF,MisZ) %>%
    pivot_longer(c(LOEUF,MisZ),names_to="metric",values_to="value") %>%
    filter(is.finite(value)) %>%
    mutate(hit_group=factor(hit_group,levels=c("1-hit","2+ hit")),
           metric=recode(metric,LOEUF="LOEUF",MisZ="Missense Z"),
           metric=factor(metric,levels=c("LOEUF","Missense Z")))

  ggplot(d,aes(hit_group,value,fill=hit_group)) +
    geom_violin(width=.78,trim=TRUE,alpha=.45,color="grey40",linewidth=.4) +
    geom_boxplot(width=.10,outlier.shape=NA,fill="white",linewidth=.4) +
    stat_summary(fun=median,geom="point",shape=23,size=2.8,fill="#D62728") +
    facet_wrap(~metric,scales="free_y",nrow=1) +
    labs(x=NULL,y="Observed gene-hit distribution") +
    theme_classic(base_size=10) +
    theme(legend.position="none",strip.background=element_blank(),
          strip.text=element_text(face="bold"))
}

############################################################
# 6. Null distribution of Δmedian
############################################################

plot_continuous_null <- function(disorder){

  metrics <- c("LOEUF","Missense Z")
  d <- get_perm(disorder,metrics)

  stat <- results %>%
    filter(.data$disorder==.env$disorder,metric %in% metrics) %>%
    mutate(metric=factor(metric,levels=metrics),
           label=paste0("Observed Δ = ",round(observed_diff,3),
                        "\nP = ",sapply(P_empirical,fmt_p),
                        "\nFDR = ",sapply(FDR_BH,fmt_p)))

  d$metric <- factor(d$metric,levels=metrics)

  ggplot(d,aes(diff)) +
    geom_histogram(aes(y=after_stat(density)),bins=60,fill="grey85",color="white",linewidth=.2) +
    geom_density(color="#2C7FB8",linewidth=.9,adjust=1.05) +
    geom_vline(data=stat,aes(xintercept=observed_diff),color="#D62728",linewidth=1) +
    geom_text(data=stat,aes(x=-Inf,y=Inf,label=label),
              hjust=-.05,vjust=1.2,size=3,color="#D62728",inherit.aes=FALSE) +
    facet_wrap(~metric,scales="free",nrow=1) +
    labs(x=expression(Delta*" median (2+ minus 1-hit)"),y="Permutation density") +
    theme_classic(base_size=10) +
    theme(strip.background=element_blank(),strip.text=element_text(face="bold"))
}

############################################################
# 7. Observed threshold proportions
############################################################

plot_binary_observed <- function(disorder){

  metrics <- c("LOEUF < 0.45","pLI >= 0.9")

  d <- results %>%
    filter(.data$disorder==.env$disorder,metric %in% metrics) %>%
    select(metric,observed_1hit,observed_2plus) %>%
    pivot_longer(c(observed_1hit,observed_2plus),names_to="group",values_to="value") %>%
    mutate(group=recode(group,observed_1hit="1-hit",observed_2plus="2+ hit"),
           group=factor(group,levels=c("1-hit","2+ hit")),
           metric=factor(metric,levels=metrics))

  ggplot(d,aes(group,value,fill=group)) +
    geom_col(width=.58) +
    geom_text(aes(label=sprintf("%.1f%%",value)),vjust=-.4,size=3) +
    facet_wrap(~metric,scales="free_y",nrow=1) +
    labs(x=NULL,y="Observed constrained gene hits (%)") +
    expand_limits(y=0) +
    theme_classic(base_size=10) +
    theme(legend.position="none",strip.background=element_blank(),
          strip.text=element_text(face="bold"))
}

############################################################
# 8. Null distribution of Δproportion
############################################################

plot_binary_null <- function(disorder){

  metrics <- c("LOEUF < 0.45","pLI >= 0.9")
  d <- get_perm(disorder,metrics,scale_factor=100)

  stat <- results %>%
    filter(.data$disorder==.env$disorder,metric %in% metrics) %>%
    mutate(metric=factor(metric,levels=metrics),
           label=paste0("Observed Δ = ",round(observed_diff,2)," pp",
                        "\nP = ",sapply(P_empirical,fmt_p),
                        "\nFDR = ",sapply(FDR_BH,fmt_p)))

  d$metric <- factor(d$metric,levels=metrics)

  ggplot(d,aes(diff)) +
    geom_histogram(aes(y=after_stat(density)),bins=60,fill="grey85",color="white",linewidth=.2) +
    geom_density(color="#2C7FB8",linewidth=.9,adjust=1.05) +
    geom_vline(data=stat,aes(xintercept=observed_diff),color="#D62728",linewidth=1) +
    geom_text(data=stat,aes(x=-Inf,y=Inf,label=label),
              hjust=-.05,vjust=1.2,size=3,color="#D62728",inherit.aes=FALSE) +
    facet_wrap(~metric,scales="free",nrow=1) +
    labs(x=expression(Delta*" proportion (2+ minus 1-hit; percentage points)"),
         y="Permutation density") +
    theme_classic(base_size=10) +
    theme(strip.background=element_blank(),strip.text=element_text(face="bold"))
}

############################################################
# 9. Final figure: one PDF per disorder
############################################################

plot_disorder <- function(disorder){

  p1 <- plot_continuous_observed(disorder)
  p2 <- plot_continuous_null(disorder)
  p3 <- plot_binary_observed(disorder)
  p4 <- plot_binary_null(disorder)

  fig <- (p1 / p2) | (p3 / p4)
  fig <- fig + plot_annotation(
    title=paste0(disorder," | gnomAD constraint architecture"),
    caption="Observed distributions/proportions are shown separately from the permutation null distributions. Red lines indicate the observed 2+ minus 1-hit statistic."
  )

  ggsave(file.path(outdir,paste0("Figure_gnomAD_constraint_",disorder,".pdf")),
         fig,width=12,height=8)
}

plot_disorder("ASD")
plot_disorder("DD")

############################################################
# 10. Final result table
############################################################

result_show <- results %>%
  select(disorder,role,metric,N_1hit,N_2plus,
         observed_1hit,observed_2plus,observed_diff,
         null_diff_mean,null_diff_L95,null_diff_U95,
         P_empirical,FDR_BH)

print(result_show,n=Inf)

# Ensure current result table is also written when loading cache
write.csv(results,file.path(outdir,"gnomAD_constraint_results.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(outdir,"99_sessionInfo.txt"))

cat("\nDone:",outdir,"\n")
