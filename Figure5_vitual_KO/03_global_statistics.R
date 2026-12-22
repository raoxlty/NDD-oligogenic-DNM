suppressPackageStartupMessages({
  library(data.table)
})

# 01. Configuration
ROOT <- Sys.getenv("VIRTUAL_KO_ROOT", unset = getwd())
IN <- file.path(ROOT,"summary/16pair_paired_KO/expression5000")
OUT <- file.path(IN,"global_perturbation")

dir.create(OUT,recursive=TRUE,showWarnings=FALSE)

CELL <- c("NPC","EX_cor")
METRIC <- c("Mean","Median","RMS","P90","P95","P99")
# 02. Read results
pair <- fread(file.path(IN,"05_pair_level_summary.csv"))
pair <- pair[Metric %in% METRIC]
seed <- fread(file.path(IN,"04_paired_comparison_seed.csv"))
seed <- seed[Metric %in% METRIC]

stopifnot(all(pair$N_seeds==10))
stopifnot(all(is.finite(pair$Median_ratio_max)))
stopifnot(all(pair$Median_ratio_max>0))

pair[,Pair_label:=paste(Gene_A,Gene_B,sep=" / ")]
seed[,Pair_label:=paste(Gene_A,Gene_B,sep=" / ")]

pair[,Cell_type:=factor(Cell_type,levels=CELL)]
seed[,Cell_type:=factor(Cell_type,levels=CELL)]
pair[,Metric:=factor(Metric,levels=METRIC)]
seed[,Metric:=factor(Metric,levels=METRIC)]

pair[,Log2_ratio:=log2(Median_ratio_max)]
seed[,Log2_ratio:=log2(Ratio_max)]

pair[,Percent_change:=100*(Median_ratio_max-1)]

pair_order <- unique(pair[order(Pair_ID),Pair_label])
pair[,Pair_label:=factor(Pair_label,levels=rev(pair_order))]
seed[,Pair_label:=factor(Pair_label,levels=rev(pair_order))]

main <- pair[Metric=="Mean"]
main_seed <- seed[Metric=="Mean"]

# 03. Pair-level statistical analysis
stats <- pair[,{
  r <- Median_ratio_max
  lr <- log2(r)
  nonzero <- lr[lr!=0]

  list(
    N_pairs=.N,
    N_enhanced=sum(r>1),
    N_reduced=sum(r<1),
    N_equal=sum(r==1),
    Prop_enhanced=mean(r>1),
    Median_ratio=median(r),
    Ratio_Q25=unname(quantile(r,0.25)),
    Ratio_Q75=unname(quantile(r,0.75)),
    Median_percent_change=100*(median(r)-1),
    P_wilcoxon=wilcox.test(lr,mu=0,alternative="two.sided",
                          exact=NULL)$p.value,
    P_sign=if(length(nonzero))
      binom.test(sum(nonzero>0),length(nonzero),p=0.5)$p.value
      else 1,
    N_all10_enhanced=sum(N_DKO_gt_both==10),
    N_atleast8_enhanced=sum(N_DKO_gt_both>=8)
  )
},by=.(Cell_type,Metric)]

stats[,FDR_all:=p.adjust(P_wilcoxon,method="BH")]
stats[,FDR_within_metric:=p.adjust(P_wilcoxon,method="BH"),by=Metric]
stats[,FDR_sign_all:=p.adjust(P_sign,method="BH")]

setorder(stats,Cell_type,Metric)
fwrite(stats,file.path(OUT,"01_global_statistical_tests.csv"))

cat("\n========== GLOBAL STATISTICAL TESTS ==========\n")
print(stats[,.(Cell_type,Metric,N_pairs,N_enhanced,
               Median_ratio,P_wilcoxon,FDR_all,P_sign)])

# Within each seed, normalize all three conditions to
# the stronger single KO.

norm <- main_seed[, .(
  Pair_ID,Pair_label,Cell_type,Seed,
  Weaker_SKO=pmin(A_KO,B_KO)/Max_SKO,
  Stronger_SKO=1,
  DKO=AB_DKO/Max_SKO
)]

norm <- melt(norm,
  id.vars=c("Pair_ID","Pair_label","Cell_type","Seed"),
  variable.name="Condition",value.name="Relative_distance")

norm_pair <- norm[, .(
  Relative_distance=median(Relative_distance,na.rm=TRUE)
),by=.(Pair_ID,Pair_label,Cell_type,Condition)]

norm_pair[,Condition:=factor(Condition,
  levels=c("Weaker_SKO","Stronger_SKO","DKO"))]

fwrite(norm_pair,file.path(OUT,"02_normalized_pair_metrics.csv"))
# 09. Comparison between cell types
cross <- dcast(pair,Pair_ID+Gene_A+Gene_B+Metric~Cell_type,
               value.var="Median_ratio_max")

cross <- cross[complete.cases(NPC,EX_cor)]
cross[,Delta_log2:=log2(NPC)-log2(EX_cor)]

cross_stats <- cross[, .(
  N_pairs=.N,
  Median_NPC=median(NPC),
  Median_EX_cor=median(EX_cor),
  Median_delta_log2=median(Delta_log2),
  Spearman_rho=cor(NPC,EX_cor,method="spearman"),
  P_correlation=cor.test(NPC,EX_cor,method="spearman",
                         exact=FALSE)$p.value,
  P_paired=wilcox.test(Delta_log2,mu=0,
                      alternative="two.sided",exact=NULL)$p.value
),by=Metric]

cross_stats[,FDR_paired:=p.adjust(P_paired,method="BH")]
cross_stats[,FDR_correlation:=p.adjust(P_correlation,method="BH")]

fwrite(cross,file.path(OUT,"03_cross_cell_pair_results.csv"))
fwrite(cross_stats,file.path(OUT,"04_cross_cell_statistics.csv"))
# 10. Export publication tables
final <- main[, .(
  Pair_ID,Gene_A,Gene_B,Cell_type,N_seeds,
  Mean_A,Mean_B,Mean_AB,
  Median_ratio_max,Ratio_Q25,Ratio_Q75,
  Percent_change,N_DKO_gt_both,Prop_DKO_gt_both
)]

setorder(final,Pair_ID,Cell_type)
fwrite(final,file.path(OUT,"05_main_pair_results.csv"))
