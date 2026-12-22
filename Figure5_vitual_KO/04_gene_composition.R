suppressPackageStartupMessages({
  library(data.table)
})

# 01. Configuration
ROOT <- Sys.getenv("VIRTUAL_KO_ROOT", unset = getwd())
IN <- file.path(ROOT,"summary/16pair_paired_KO/expression5000")
OUT <- file.path(IN,"gene_level_comparison")

dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
TOP_PCT <- c(0.01,0.05,0.10)
MAIN_PCT <- 0.05
MIN_STABLE <- 0.80
MIN_GAIN <- 0.20

CELL <- c("NPC","EX_cor")
jaccard <- function(a,b){
  u <- sum(a|b)
  if(u==0) return(NA_real_)
  sum(a&b)/u
}

# Include all ties at the top-k boundary
top_flag <- function(x,p){
  k <- ceiling(length(x)*p)
  cutoff <- sort(x,decreasing=TRUE)[k]
  x>=cutoff
}

ID <- c("Pair_ID","Gene_A","Gene_B","Cell_type","Seed")
PAIR <- c("Pair_ID","Gene_A","Gene_B","Cell_type")

# 02. Read existing gene-level results
cat("\n========== READ GENE DISTANCES ==========\n")

d <- fread(file.path(IN,"02_gene_distances_wide.csv"),
  select=c(ID,"gene","A_KO","B_KO","AB_DKO",
           "Rank_A","Rank_B","Rank_AB","Rank_gain"))

stopifnot(nrow(d)==1549380L)
stopifnot(!any(d$gene==d$Gene_A | d$gene==d$Gene_B))

qc <- d[,.N,by=ID]
stopifnot(nrow(qc)==310L,all(qc$N==4998L))

d[,Max_rank_SKO:=pmax(Rank_A,Rank_B)]
pair_info <- unique(d[,..PAIR])
pair_info[,Pair_label:=paste(Gene_A,Gene_B,sep=" / ")]
pair_order <- unique(pair_info[order(Pair_ID),Pair_label])

format_pair <- function(x){
  x[,Pair_label:=factor(paste(Gene_A,Gene_B,sep=" / "),
                       levels=rev(pair_order))]
  x[,Cell_type:=factor(Cell_type,levels=CELL)]
  x
}

cat("Gene-level rows:",nrow(d),"\n")
cat("Valid tasks:",nrow(qc),"\n")

# 03. Whole-profile correlation
cat("\n========== PROFILE CORRELATION ==========\n")

cor_seed <- d[, .(
  Cor_A_B=cor(Rank_A,Rank_B,method="spearman"),
  Cor_AB_A=cor(Rank_AB,Rank_A,method="spearman"),
  Cor_AB_B=cor(Rank_AB,Rank_B,method="spearman"),
  Cor_AB_MaxRank=cor(Rank_AB,Max_rank_SKO,method="spearman")
),by=ID]

cor_pair <- cor_seed[, .(
  N_seeds=uniqueN(Seed),
  Cor_A_B=median(Cor_A_B,na.rm=TRUE),
  Cor_AB_A=median(Cor_AB_A,na.rm=TRUE),
  Cor_AB_B=median(Cor_AB_B,na.rm=TRUE),
  Cor_AB_MaxRank=median(Cor_AB_MaxRank,na.rm=TRUE)
),by=PAIR]

fwrite(cor_seed,file.path(OUT,"01_correlation_seed.csv"))
fwrite(cor_pair,file.path(OUT,"02_correlation_pair.csv"))

# 04. Top-ranked gene composition and overlap
cat("\n========== TOP GENE COMPOSITION ==========\n")

overlap_list <- vector("list",length(TOP_PCT))

for(i in seq_along(TOP_PCT)){
  p <- TOP_PCT[i]

  d[,`:=`(
    Top_A=top_flag(A_KO,p),
    Top_B=top_flag(B_KO,p),
    Top_AB=top_flag(AB_DKO,p)
  ),by=ID]

  z <- d[,{
    a <- Top_A
    b <- Top_B
    ab <- Top_AB
    u <- a|b

    n_ab <- sum(ab)
    shared <- sum(ab&a&b)
    a_only <- sum(ab&a&!b)
    b_only <- sum(ab&b&!a)
    dko_only <- sum(ab&!u)

    list(
      N_genes=.N,
      N_top_A=sum(a),
      N_top_B=sum(b),
      N_top_AB=n_ab,
      N_union_SKO=sum(u),
      N_shared=shared,
      N_A_only=a_only,
      N_B_only=b_only,
      N_DKO_only=dko_only,
      Shared=shared/n_ab,
      A_only=a_only/n_ab,
      B_only=b_only/n_ab,
      DKO_only=dko_only/n_ab,
      Jaccard_A_B=jaccard(a,b),
      Jaccard_AB_A=jaccard(ab,a),
      Jaccard_AB_B=jaccard(ab,b),
      Jaccard_AB_Union=jaccard(ab,u),
      Coverage_SKO=sum(ab&u)/n_ab,
      Random_expected_DKO_only=1-sum(u)/.N
    )
  },by=ID]

  z[,Top_pct:=p]
  overlap_list[[i]] <- z
  cat("Completed top",100*p,"%\n")
}

overlap_seed <- rbindlist(overlap_list)

overlap_pair <- overlap_seed[, .(
  N_seeds=uniqueN(Seed),
  Mean_N_top_AB=mean(N_top_AB),
  Mean_N_DKO_only=mean(N_DKO_only),
  Shared=mean(Shared),
  A_only=mean(A_only),
  B_only=mean(B_only),
  DKO_only=mean(DKO_only),
  DKO_only_Q25=unname(quantile(DKO_only,0.25)),
  DKO_only_Q75=unname(quantile(DKO_only,0.75)),
  Jaccard_A_B=median(Jaccard_A_B),
  Jaccard_AB_A=median(Jaccard_AB_A),
  Jaccard_AB_B=median(Jaccard_AB_B),
  Jaccard_AB_Union=median(Jaccard_AB_Union),
  Coverage_SKO=mean(Coverage_SKO),
  Random_expected_DKO_only=mean(Random_expected_DKO_only)
),by=c(PAIR,"Top_pct")]

fwrite(overlap_seed,file.path(OUT,"03_overlap_seed.csv"))
fwrite(overlap_pair,file.path(OUT,"04_overlap_pair.csv"))

# 05. Stable gene-level rank changes
cat("\n========== STABLE GENE-LEVEL CHANGES ==========\n")

d[,`:=`(
  Top_A=top_flag(A_KO,MAIN_PCT),
  Top_B=top_flag(B_KO,MAIN_PCT),
  Top_AB=top_flag(AB_DKO,MAIN_PCT)
),by=ID]

d[,DKO_only:=Top_AB & !Top_A & !Top_B]

gene <- d[, .(
  N_seeds=uniqueN(Seed),
  Median_rank_A=median(Rank_A),
  Median_rank_B=median(Rank_B),
  Median_rank_AB=median(Rank_AB),
  Median_rank_gain=median(Rank_gain),
  Mean_rank_gain=mean(Rank_gain),
  Prop_positive_gain=mean(Rank_gain>0),
  Prop_gain_ge_020=mean(Rank_gain>=MIN_GAIN),
  Prop_top_A=mean(Top_A),
  Prop_top_B=mean(Top_B),
  Prop_top_AB=mean(Top_AB),
  Prop_DKO_only=mean(DKO_only)
),by=c(PAIR,"gene")]

gene[,Stable_DKO_only:=
       Prop_top_AB>=MIN_STABLE &
       Prop_DKO_only>=MIN_STABLE]

gene[,Stable_rank_gain:=
       Stable_DKO_only &
       Median_rank_gain>=MIN_GAIN]

setorder(gene,Pair_ID,Cell_type,-Median_rank_gain)

fwrite(gene,file.path(OUT,"05_gene_rank_summary.csv"))

stable <- gene[Stable_DKO_only==TRUE]
candidate <- gene[Stable_rank_gain==TRUE]

fwrite(stable,file.path(OUT,"06_stable_DKO_only_genes.csv"))
fwrite(candidate,file.path(OUT,"07_stable_rank_gain_genes.csv"))

candidate_summary <- gene[, .(
  N_genes=.N,
  N_stable_DKO_only=sum(Stable_DKO_only),
  N_stable_rank_gain=sum(Stable_rank_gain)
),by=PAIR]

fwrite(candidate_summary,
       file.path(OUT,"08_candidate_gene_counts.csv"))
