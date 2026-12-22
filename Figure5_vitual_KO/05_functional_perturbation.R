suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(Matrix)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(GO.db)
})

# 00. Configuration

ROOT <- Sys.getenv("VIRTUAL_KO_ROOT", unset = getwd())
BASE <- Sys.getenv("NDD_PROJECT_ROOT", unset = getwd())

IN <- file.path(ROOT,"summary/16pair_paired_KO/expression5000")
OUT <- file.path(IN,"functional_perturbation")
EXP <- file.path(ROOT,"data/processed/expression5000")

module_file <- file.path(BASE,"05_multihit_architecture/03_new_gene_pair/07_mutability_permutation/05_module_analysis/02_integrated_M01_M07_energy_v1/01_M01_M07_background_master.tsv")
sfari_file <- file.path(BASE,"01_base_file/high_confidence_gene_sfari_clinGen.xlsx")
ddg2p_file <- file.path(BASE,"01_base_file/G2P_DD_2026-09-23.csv")
gene_file <- file.path(IN,"02_gene_distances_wide.csv")

dir.create(OUT,recursive=TRUE,showWarnings=FALSE)

N_CORE <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK","4"))
if(is.na(N_CORE) || N_CORE<1L) N_CORE <- 4L
setDTthreads(N_CORE)

TOP_PCT <- 0.05
MIN_STABLE <- 0.80
MIN_SET_SIZE <- 10L
MIN_HK <- 5L
N_SEEDS <- 10L

RUN_GO <- TRUE
RUN_MATCHED <- TRUE

ID <- c("Pair_ID","Gene_A","Gene_B","Cell_type","Seed")
PAIR <- c("Pair_ID","Gene_A","Gene_B","Cell_type")
CELL <- c("NPC","EX_cor")
GROUPS <- c("Shared","A_only","B_only","Neither")
MODULES <- sprintf("M%02d",1:7)
SET_ORDER <- c(MODULES,"ASD_risk","DD_risk","Housekeeping")

CELL_COL <- c(NPC="#477CA8",EX_cor="#36978A")
GROUP_COL <- c(Shared="#C76B42",A_only="#477CA8",
               B_only="#36978A",Neither="#999999")
COND_COL <- c(A_KO="#9EB6C8",B_KO="#477CA8",AB_DKO="#C76B42")

SET_LABEL <- setNames(
  c(MODULES,"ASD risk","DD risk","HK"),
  SET_ORDER
)

clean_gene <- function(x){
  x <- toupper(trimws(as.character(x)))
  sort(unique(x[!is.na(x) & nzchar(x)]))
}

med <- function(x){
  x <- x[is.finite(x)]
  if(length(x)) as.numeric(median(x)) else NA_real_
}

safe_ratio <- function(a,b){
  ifelse(is.finite(b) & b>0,a/b,NA_real_)
}

wilcox_p <- function(x,mu=0){
  x <- x[is.finite(x)]
  if(length(x)<3L) return(NA_real_)
  if(all(x==mu)) return(1)
  suppressWarnings(wilcox.test(x,mu=mu,exact=FALSE)$p.value)
}

top_flag <- function(x,p=TOP_PCT){
  frank(-x,ties.method="min")<=ceiling(length(x)*p)
}

percentile <- function(x){
  if(length(x)<=1L) return(rep(0.5,length(x)))
  (frank(x,ties.method="average")-1)/(length(x)-1)
}

p_label <- function(x){
  ifelse(is.na(x),"",ifelse(x<0.001,"***",
    ifelse(x<0.01,"**",ifelse(x<0.05,"*",""))))
}

aggregate_seeds <- function(x,bycols,metrics){
  x[,c(list(N_seeds=uniqueN(Seed)),lapply(.SD,med)),
    by=bycols,.SDcols=metrics]
}

adjust_family <- function(x,pcols){
  for(p in pcols){
    f <- sub("^P_","FDR_",p)
    x[,(f):=p.adjust(get(p),method="BH")]
  }
  x
}

cat("\n========== FUNCTIONAL PERTURBATION ==========\n")
cat("Threads:",N_CORE,"\n")

# 01. Read existing gene-level results

cat("\n========== READ GENE DISTANCES ==========\n")

required <- c(ID,"gene","A_KO","B_KO","AB_DKO")
d <- fread(gene_file,select=required)

stopifnot(all(required %in% names(d)))

d[,`:=`(
  gene=toupper(trimws(gene)),
  Gene_A=toupper(trimws(Gene_A)),
  Gene_B=toupper(trimws(Gene_B))
)]

# Exclude both KO targets from all three conditions
d <- d[gene!=Gene_A & gene!=Gene_B]

stopifnot(!anyDuplicated(d[,c(ID,"gene"),with=FALSE]))
stopifnot(all(is.finite(d$A_KO)),
          all(is.finite(d$B_KO)),
          all(is.finite(d$AB_DKO)))
stopifnot(all(d$A_KO>=0),
          all(d$B_KO>=0),
          all(d$AB_DKO>=0))

task_check <- d[,.(N_genes=.N),by=ID]

stopifnot(nrow(task_check)==310L)
stopifnot(all(task_check$N_genes==4998L))

pair_info <- unique(d[,..PAIR])
pair_info[,Pair_label:=paste(Gene_A,Gene_B,sep=" / ")]
setorder(pair_info,Pair_ID,Cell_type)
pair_order <- unique(pair_info$Pair_label)

seed_check <- task_check[,.(N_seeds=uniqueN(Seed)),by=PAIR]
stopifnot(all(seed_check$N_seeds==N_SEEDS))

cat("Gene-level rows:",nrow(d),"\n")
cat("Valid tasks:",nrow(task_check),"\n")
print(seed_check[,.(N_pairs=.N),by=Cell_type])

fwrite(task_check,file.path(OUT,"00_task_check.csv"))

# Recalculate all ranks in a consistent direction:
# 0 = least perturbed; 1 = most perturbed

d[,`:=`(
  Pct_A=percentile(A_KO),
  Pct_B=percentile(B_KO),
  Pct_AB=percentile(AB_DKO),
  Top_A=top_flag(A_KO),
  Top_B=top_flag(B_KO)
),by=ID]

d[,Rank_gain:=Pct_AB-pmax(Pct_A,Pct_B)]

# Define globally stronger SKO separately for each seed

d[,Strong_A:=mean(A_KO)>=mean(B_KO),by=ID]

d[,`:=`(
  Strong_distance=fifelse(Strong_A,A_KO,B_KO),
  Strong_pct=fifelse(Strong_A,Pct_A,Pct_B)
)]

d[,`:=`(
  Delta_global_ref=AB_DKO-Strong_distance,
  Delta_pct_global_ref=Pct_AB-Strong_pct
)]

d[,N_total:=.N,by=ID]

global_seed <- d[, .(
  Global_A=mean(A_KO),
  Global_B=mean(B_KO),
  Global_AB=mean(AB_DKO),
  Global_strong=mean(Strong_distance),
  Strong_SKO=if(Strong_A[1L]) "A_KO" else "B_KO"
),by=ID]

global_seed[,`:=`(
  Global_ratio=safe_ratio(Global_AB,Global_strong),
  Global_delta=Global_AB-Global_strong
)]

fwrite(global_seed,file.path(OUT,"00_global_reference_seed.csv"))

# 02. Define four gene groups using SKO results only

cat("\n========== SKO-DEFINED GENE GROUPS ==========\n")

d[,Group:=fcase(
  Top_A & Top_B,"Shared",
  Top_A & !Top_B,"A_only",
  !Top_A & Top_B,"B_only",
  default="Neither"
)]

group_seed <- d[,{
  a <- mean(A_KO)
  b <- mean(B_KO)
  ab <- mean(AB_DKO)
  strong <- mean(Strong_distance)

  .(
    N_genes=.N,
    Mean_A=a,
    Mean_B=b,
    Mean_AB=ab,
    Mean_global_strong=strong,

    Ratio_max=safe_ratio(ab,max(a,b)),
    Delta_max=ab-max(a,b),

    Ratio_global_ref=safe_ratio(ab,strong),
    Delta_global_ref=ab-strong,

    Pct_A=mean(Pct_A),
    Pct_B=mean(Pct_B),
    Pct_AB=mean(Pct_AB),

    Rank_gain=mean(Rank_gain),
    Pct_gain_global_ref=mean(Delta_pct_global_ref),

    Contribution=sum(Delta_global_ref)/N_total[1L]
  )
},by=c(ID,"Group")]

# Verify that group contributions sum to global change

check <- group_seed[,.(Reconstructed=sum(Contribution)),by=ID]
check <- merge(check,global_seed[,c(ID,"Global_delta"),with=FALSE],by=ID)

stopifnot(isTRUE(all.equal(
  check$Reconstructed,check$Global_delta,
  tolerance=1e-8
)))

group_metrics <- setdiff(names(group_seed),c(ID,"Group"))

group_pair <- aggregate_seeds(
  group_seed,c(PAIR,"Group"),group_metrics
)

# Use mean across seeds for additive contribution decomposition

group_contrib <- group_seed[, .(
  Mean_contribution=mean(Contribution)
),by=c(PAIR,"Group")]

group_pair <- merge(group_pair,group_contrib,by=c(PAIR,"Group"))

group_stats <- group_pair[N_seeds==N_SEEDS, .(
  N_pairs=.N,
  N_enhanced=sum(Ratio_max>1,na.rm=TRUE),
  Median_N_genes=med(N_genes),
  Median_ratio=med(Ratio_max),
  Median_delta=med(Delta_max),
  Median_rank_gain=med(Rank_gain),
  Median_pct_gain_global_ref=med(Pct_gain_global_ref),
  P_ratio=wilcox_p(log2(Ratio_max)),
  P_rank_gain=wilcox_p(Rank_gain),
  P_pct_gain=wilcox_p(Pct_gain_global_ref)
),by=.(Cell_type,Group)]

group_stats <- adjust_family(
  group_stats,c("P_ratio","P_rank_gain","P_pct_gain")
)

# Direct paired comparisons between gene groups
# Common globally stronger SKO reference

group_wide <- dcast(
  group_pair[N_seeds==N_SEEDS],
  Pair_ID+Gene_A+Gene_B+Cell_type~Group,
  value.var="Ratio_global_ref"
)

group_comparisons <- rbindlist(lapply(
  c("A_only","B_only","Neither"),function(g){

    group_wide[,{
      delta <- log2(Shared)-log2(get(g))
      .(
        Comparison=paste("Shared",g,sep="_vs_"),
        N_pairs=sum(is.finite(delta)),
        Median_log2_difference=med(delta),
        P=wilcox_p(delta)
      )
    },by=Cell_type]
  }
))

group_comparisons[,FDR:=p.adjust(P,"BH")]

fwrite(group_seed,file.path(OUT,"01_group_seed.csv"))
fwrite(group_pair,file.path(OUT,"02_group_pair.csv"))
fwrite(group_stats,file.path(OUT,"03_group_statistics.csv"))
fwrite(group_comparisons,file.path(OUT,"04_group_paired_comparisons.csv"))

print(group_stats)

# 03. Stable shared SKO-perturbed genes

cat("\n========== STABLE SHARED GENES ==========\n")

shared <- d[, .(
  N_seeds=uniqueN(Seed),
  Prop_shared=mean(Top_A & Top_B),
  Prop_top_A=mean(Top_A),
  Prop_top_B=mean(Top_B)
),by=c(PAIR,"gene")]

shared[,Stable_shared:=N_seeds==N_SEEDS &
                         Prop_shared>=MIN_STABLE]

shared_count <- shared[, .(
  N_background=.N,
  N_stable_shared=sum(Stable_shared)
),by=PAIR]

fwrite(shared[Stable_shared==TRUE],
       file.path(OUT,"05_stable_shared_genes.csv"))
fwrite(shared_count,
       file.path(OUT,"06_stable_shared_counts.csv"))

print(shared_count[, .(
  N_pairs=.N,
  Median_shared=med(N_stable_shared),
  Min_shared=min(N_stable_shared),
  Max_shared=max(N_stable_shared)
),by=Cell_type])

# 04. Define the 10 predefined gene sets

cat("\n========== PREDEFINED GENE SETS ==========\n")

# 04.1. Original M01-M07 modules

module_master <- fread(module_file)

stopifnot(all(c("gene",MODULES) %in% names(module_master)))

module_sets <- setNames(lapply(MODULES,function(m){
  clean_gene(module_master$gene[which(module_master[[m]]==1)])
}),MODULES)

# 04.2. ASD risk genes: SFARI score = 1

sfari <- as.data.table(read_xlsx(
  sfari_file,sheet="SFARI-Gene_genes_07-12-2026rele"
))

asd_risk <- clean_gene(sfari[gene_score==1,gene_symbol])

# 04.3. DD risk genes:
# Monoallelic + definitive/strong

ddg2p <- fread(ddg2p_file,check.names=FALSE)

dd_risk <- clean_gene(ddg2p[
  grepl("^monoallelic",tolower(`allelic requirement`)) &
  tolower(confidence) %in% c("definitive","strong"),
  `gene symbol`
])

# 04.4. Eleven housekeeping reference genes
# Eisenberg & Levanon, Trends Genet, 2013

housekeeping <- c(
  "C1ORF43","CHMP2A","EMC7","GPI","PSMB2","PSMB4",
  "RAB7A","REEP5","SNRPD3","VCP","VPS29"
)

gene_sets <- c(module_sets,list(
  ASD_risk=asd_risk,
  DD_risk=dd_risk,
  Housekeeping=housekeeping
))

stopifnot(all(lengths(gene_sets)>0))

sets_all <- rbindlist(lapply(names(gene_sets),function(m){
  data.table(Module=m,gene=gene_sets[[m]])
}))

sets_used <- sets_all[gene %in% unique(d$gene)]

# 04.5. Coverage in each cell type

cell_universe <- unique(d[,.(Cell_type,gene)])

coverage <- merge(
  sets_all,cell_universe,
  by="gene",allow.cartesian=TRUE
)[,.(N_retained=uniqueN(gene)),by=.(Module,Cell_type)]

coverage <- merge(
  CJ(Module=SET_ORDER,Cell_type=CELL),
  coverage,by=c("Module","Cell_type"),all.x=TRUE
)

coverage[is.na(N_retained),N_retained:=0L]

coverage <- merge(
  coverage,
  sets_all[,.(N_original=uniqueN(gene)),by=Module],
  by="Module"
)

coverage[,Retained_pct:=100*N_retained/N_original]
coverage[,Module:=factor(Module,levels=SET_ORDER)]
setorder(coverage,Module,Cell_type)

fwrite(sets_all,file.path(OUT,"07_gene_sets_original.csv"))
fwrite(sets_used,file.path(OUT,"08_gene_sets_used.csv"))
fwrite(coverage,file.path(OUT,"09_gene_set_coverage.csv"))

print(coverage)

cat("\nASD risk genes:",length(asd_risk),"\n")
cat("DD risk genes:",length(dd_risk),"\n")
cat("ASD/DD overlap:",length(intersect(asd_risk,dd_risk)),"\n")

# Exact housekeeping coverage for each cell type

hk_coverage <- CJ(Cell_type=CELL,gene=housekeeping)
hk_coverage[,Retained:=FALSE]

hk_coverage[cell_universe,on=.(Cell_type,gene),Retained:=TRUE]

fwrite(hk_coverage,file.path(OUT,"10_housekeeping_coverage.csv"))
print(hk_coverage)

# 05. Functional and risk gene set perturbation

cat("\n========== GENE SET PERTURBATION ==========\n")

module_seed <- rbindlist(lapply(SET_ORDER,function(m){

  cat("Processing:",m,"\n")

  z <- d[gene %in% gene_sets[[m]]]

  zz <- z[,{
    a <- mean(A_KO)
    b <- mean(B_KO)
    ab <- mean(AB_DKO)

    pa <- mean(Pct_A)
    pb <- mean(Pct_B)
    pab <- mean(Pct_AB)

    .(
      N_genes=.N,

      Mean_A=a,
      Mean_B=b,
      Mean_AB=ab,

      Ratio_AB_A=safe_ratio(ab,a),
      Ratio_AB_B=safe_ratio(ab,b),
      Ratio_max=safe_ratio(ab,max(a,b)),
      Delta_max=ab-max(a,b),

      Ratio_global_ref=safe_ratio(ab,mean(Strong_distance)),

      Pct_A=pa,
      Pct_B=pb,
      Pct_AB=pab,

      Pct_gain_AB_A=pab-pa,
      Pct_gain_AB_B=pab-pb,
      Pct_gain_max=pab-max(pa,pb),

      Rank_gain=mean(Rank_gain),
      Pct_gain_global_ref=mean(Delta_pct_global_ref)
    )
  },by=ID]

  min_n <- if(m=="Housekeeping") MIN_HK else MIN_SET_SIZE

  zz <- zz[N_genes>=min_n]
  zz[,Module:=m]
  zz

}),fill=TRUE)

# Normalize set mean distances to the corresponding global mean
# This measures relative concentration of perturbation

module_seed <- merge(module_seed,global_seed,by=ID)

module_seed[,`:=`(
  Relative_A=safe_ratio(Mean_A,Global_A),
  Relative_B=safe_ratio(Mean_B,Global_B),
  Relative_AB=safe_ratio(Mean_AB,Global_AB)
)]

module_seed[,Relative_gain_max:=
  Relative_AB-pmax(Relative_A,Relative_B)]

module_metrics <- setdiff(
  names(module_seed),c(ID,"Module","Strong_SKO")
)

module_pair <- aggregate_seeds(
  module_seed,c(PAIR,"Module"),module_metrics
)

module_stats <- module_pair[N_seeds==N_SEEDS, .(
  N_pairs=.N,
  Median_N_genes=med(N_genes),
  N_enhanced=sum(Ratio_max>1,na.rm=TRUE),

  Median_ratio=med(Ratio_max),
  Median_delta=med(Delta_max),

  Median_pct_A=med(Pct_A),
  Median_pct_B=med(Pct_B),
  Median_pct_AB=med(Pct_AB),

  Median_pct_gain=med(Pct_gain_max),
  Median_rank_gain=med(Rank_gain),

  Median_relative_A=med(Relative_A),
  Median_relative_B=med(Relative_B),
  Median_relative_AB=med(Relative_AB),
  Median_relative_gain=med(Relative_gain_max),

  P_ratio=wilcox_p(log2(Ratio_max)),
  P_pct_gain=wilcox_p(Pct_gain_max),
  P_rank_gain=wilcox_p(Rank_gain),
  P_relative_gain=wilcox_p(Relative_gain_max),

  P_pct_A=wilcox_p(Pct_A,0.5),
  P_pct_B=wilcox_p(Pct_B,0.5),
  P_pct_AB=wilcox_p(Pct_AB,0.5)
),by=.(Cell_type,Module)]

module_stats <- adjust_family(
  module_stats,c("P_ratio","P_pct_gain","P_rank_gain",
    "P_relative_gain","P_pct_A","P_pct_B","P_pct_AB")
)

fwrite(module_seed,file.path(OUT,"11_module_seed.csv"))
fwrite(module_pair,file.path(OUT,"12_module_pair.csv"))
fwrite(module_stats,file.path(OUT,"13_module_statistics.csv"))

print(module_stats[, .(
  Cell_type,Module,N_pairs,Median_N_genes,
  Median_ratio,FDR_ratio,Median_pct_gain,FDR_pct_gain
)])

# 06. Direct comparison against housekeeping genes

cat("\n========== HOUSEKEEPING REFERENCE ==========\n")

TEST_SETS <- setdiff(SET_ORDER,"Housekeeping")

hk_seed <- rbindlist(lapply(TEST_SETS,function(m){

  target <- gene_sets[[m]]
  hk <- housekeeping

  # Remove overlapping genes from both comparison groups
  overlap <- intersect(target,hk)
  target <- setdiff(target,overlap)
  hk <- setdiff(hk,overlap)

  z <- d[gene %in% c(target,hk)]
  z[,In_target:=gene %in% target]

  zz <- z[,{
    s <- In_target
    h <- !s

    if(sum(s)<MIN_SET_SIZE || sum(h)<MIN_HK){
      NULL
    } else {

      ta <- mean(Pct_A[s])
      tb <- mean(Pct_B[s])
      tab <- mean(Pct_AB[s])

      ha <- mean(Pct_A[h])
      hb <- mean(Pct_B[h])
      hab <- mean(Pct_AB[h])

      ea <- ta-ha
      eb <- tb-hb
      eab <- tab-hab

      da <- mean(A_KO[s])
      db <- mean(B_KO[s])
      dab <- mean(AB_DKO[s])

      dha <- mean(A_KO[h])
      dhb <- mean(B_KO[h])
      dhab <- mean(AB_DKO[h])

      ra <- safe_ratio(da,dha)
      rb <- safe_ratio(db,dhb)
      rab <- safe_ratio(dab,dhab)

      .(
        N_target=sum(s),
        N_HK=sum(h),

        Target_pct_A=ta,
        Target_pct_B=tb,
        Target_pct_AB=tab,

        HK_pct_A=ha,
        HK_pct_B=hb,
        HK_pct_AB=hab,

        Excess_A=ea,
        Excess_B=eb,
        Excess_AB=eab,

        Gain_AB_A=eab-ea,
        Gain_AB_B=eab-eb,
        Gain_AB_max=eab-max(ea,eb),

        Target_distance_A=da,
        Target_distance_B=db,
        Target_distance_AB=dab,

        HK_distance_A=dha,
        HK_distance_B=dhb,
        HK_distance_AB=dhab,

        Target_HK_ratio_A=ra,
        Target_HK_ratio_B=rb,
        Target_HK_ratio_AB=rab,

        Relative_distance_gain=log2(rab)-max(log2(ra),log2(rb))
      )
    }
  },by=ID]

  if(nrow(zz)>0){
    zz[,`:=`(Module=m,N_overlap_removed=length(overlap))]
  }

  zz

}),fill=TRUE)

if(nrow(hk_seed)>0){

  hk_metrics <- setdiff(names(hk_seed),c(ID,"Module"))

  hk_pair <- aggregate_seeds(
    hk_seed,c(PAIR,"Module"),hk_metrics
  )

  hk_stats <- hk_pair[N_seeds==N_SEEDS, .(
    N_pairs=.N,
    Median_N_target=med(N_target),
    Median_N_HK=med(N_HK),

    Median_excess_A=med(Excess_A),
    Median_excess_B=med(Excess_B),
    Median_excess_AB=med(Excess_AB),

    Median_gain_AB_A=med(Gain_AB_A),
    Median_gain_AB_B=med(Gain_AB_B),
    Median_gain_AB_max=med(Gain_AB_max),

    Median_distance_ratio_A=med(Target_HK_ratio_A),
    Median_distance_ratio_B=med(Target_HK_ratio_B),
    Median_distance_ratio_AB=med(Target_HK_ratio_AB),

    Median_relative_distance_gain=med(Relative_distance_gain),

    P_excess_A=wilcox_p(Excess_A),
    P_excess_B=wilcox_p(Excess_B),
    P_excess_AB=wilcox_p(Excess_AB),

    P_gain_AB_A=wilcox_p(Gain_AB_A),
    P_gain_AB_B=wilcox_p(Gain_AB_B),
    P_gain_AB_max=wilcox_p(Gain_AB_max),

    P_distance_ratio_AB=wilcox_p(log2(Target_HK_ratio_AB)),
    P_relative_distance_gain=wilcox_p(Relative_distance_gain)
  ),by=.(Cell_type,Module)]

  hk_stats <- adjust_family(
    hk_stats,grep("^P_",names(hk_stats),value=TRUE)
  )

  fwrite(hk_seed,file.path(OUT,"14_housekeeping_comparison_seed.csv"))
  fwrite(hk_pair,file.path(OUT,"15_housekeeping_comparison_pair.csv"))
  fwrite(hk_stats,file.path(OUT,"16_housekeeping_comparison_statistics.csv"))

  print(hk_stats[, .(
    Cell_type,Module,N_pairs,Median_N_HK,
    Median_excess_AB,FDR_excess_AB,
    Median_gain_AB_max,FDR_gain_AB_max
  )])

} else {
  warning("Insufficient housekeeping genes for comparison")
}

# 07. Expression-matched background comparison

matched_seed <- data.table()

if(RUN_MATCHED){

  cat("\n========== EXPRESSION-MATCHED BACKGROUND ==========\n")

  expr <- rbindlist(lapply(CELL,function(ct){

    f <- file.path(EXP,paste0(ct,"_expression5000_CPM.rds"))
    mat <- readRDS(f)

    stopifnot(!is.null(rownames(mat)))
    stopifnot(nrow(mat)==5000L)

    e <- data.table(
      Cell_type=ct,
      gene=toupper(trimws(rownames(mat))),
      Mean_CPM=as.numeric(Matrix::rowMeans(mat)),
      Detection=as.numeric(Matrix::rowMeans(mat>0))
    )

    # 5 x 5 expression/detection strata

    e[,Expr_bin:=pmin(5L,ceiling(
      5*frank(Mean_CPM,ties.method="average")/.N
    ))]

    e[,Det_bin:=pmin(5L,ceiling(
      5*frank(Detection,ties.method="average")/.N
    ))]

    e[,Stratum:=paste(Expr_bin,Det_bin,sep="_")]

    rm(mat)
    e
  }))

  fwrite(expr,file.path(OUT,"17_expression_strata.csv"))

  d[expr,on=.(Cell_type,gene),Stratum:=i.Stratum]
  stopifnot(!anyNA(d$Stratum))

  matched_seed <- rbindlist(lapply(SET_ORDER,function(m){

    cat("Matching:",m,"\n")

    genes <- gene_sets[[m]]
    min_n <- if(m=="Housekeeping") MIN_HK else MIN_SET_SIZE

    # Define membership before aggregation

    d[,In_set:=gene %in% genes]

    z <- d[, .(
      N_genes=.N,
      Mean_A=mean(Pct_A),
      Mean_B=mean(Pct_B),
      Mean_AB=mean(Pct_AB)
    ),by=c(ID,"Stratum","In_set")]

    target <- z[In_set==TRUE]
    bg <- z[In_set==FALSE]

    zz <- merge(
      target,bg,by=c(ID,"Stratum"),
      suffixes=c("_set","_bg")
    )

    if(!nrow(zz)) return(NULL)

    res <- zz[, .(
      N_matched=sum(N_genes_set),
      N_strata=.N,

      Set_A=weighted.mean(Mean_A_set,N_genes_set),
      Set_B=weighted.mean(Mean_B_set,N_genes_set),
      Set_AB=weighted.mean(Mean_AB_set,N_genes_set),

      Bg_A=weighted.mean(Mean_A_bg,N_genes_set),
      Bg_B=weighted.mean(Mean_B_bg,N_genes_set),
      Bg_AB=weighted.mean(Mean_AB_bg,N_genes_set)
    ),by=ID]

    total_set <- d[In_set==TRUE,.(N_total_set=.N),by=ID]
    res <- merge(res,total_set,by=ID)

    res[,Matched_fraction:=N_matched/N_total_set]

    # Require >=80% coverage by matched strata

    res <- res[N_matched>=min_n & Matched_fraction>=0.80]

    res[,`:=`(
      Excess_A=Set_A-Bg_A,
      Excess_B=Set_B-Bg_B,
      Excess_AB=Set_AB-Bg_AB,
      Module=m
    )]

    res[,`:=`(
      Gain_AB_A=Excess_AB-Excess_A,
      Gain_AB_B=Excess_AB-Excess_B,
      Gain_AB_max=Excess_AB-pmax(Excess_A,Excess_B)
    )]

    res

  }),fill=TRUE)

  d[,In_set:=NULL]

  if(nrow(matched_seed)>0){

    matched_metrics <- setdiff(
      names(matched_seed),c(ID,"Module")
    )

    matched_pair <- aggregate_seeds(
      matched_seed,c(PAIR,"Module"),matched_metrics
    )

    matched_stats <- matched_pair[N_seeds==N_SEEDS, .(
      N_pairs=.N,
      Median_N_matched=med(N_matched),
      Median_matched_fraction=med(Matched_fraction),

      Median_excess_A=med(Excess_A),
      Median_excess_B=med(Excess_B),
      Median_excess_AB=med(Excess_AB),

      Median_gain_AB_A=med(Gain_AB_A),
      Median_gain_AB_B=med(Gain_AB_B),
      Median_gain_AB_max=med(Gain_AB_max),

      P_excess_A=wilcox_p(Excess_A),
      P_excess_B=wilcox_p(Excess_B),
      P_excess_AB=wilcox_p(Excess_AB),

      P_gain_AB_A=wilcox_p(Gain_AB_A),
      P_gain_AB_B=wilcox_p(Gain_AB_B),
      P_gain_AB_max=wilcox_p(Gain_AB_max)
    ),by=.(Cell_type,Module)]

    matched_stats <- adjust_family(
      matched_stats,grep("^P_",names(matched_stats),value=TRUE)
    )

    fwrite(matched_seed,file.path(OUT,"18_matched_background_seed.csv"))
    fwrite(matched_pair,file.path(OUT,"19_matched_background_pair.csv"))
    fwrite(matched_stats,file.path(OUT,"20_matched_background_statistics.csv"))

    print(matched_stats[, .(
      Cell_type,Module,N_pairs,Median_matched_fraction,
      Median_excess_AB,FDR_excess_AB,
      Median_gain_AB_max,FDR_gain_AB_max
    )])
  }
}

# 08. GO BP enrichment of stable shared genes

ora <- data.table()

if(RUN_GO){

  cat("\n========== SHARED-GENE GO BP ENRICHMENT ==========\n")

  universe <- unique(d$gene)

  valid_symbols <- intersect(
    universe,keys(org.Hs.eg.db,keytype="SYMBOL")
  )

  go <- as.data.table(AnnotationDbi::select(
    org.Hs.eg.db,keys=valid_symbols,keytype="SYMBOL",
    columns=c("GOALL","ONTOLOGYALL")
  ))

  go <- unique(go[
    ONTOLOGYALL=="BP" & !is.na(GOALL),
    .(gene=SYMBOL,GO_ID=GOALL)
  ])

  go_sets <- lapply(split(go$gene,go$GO_ID),unique)
  go_annotated <- unique(go$gene)

  ora <- rbindlist(lapply(seq_len(nrow(pair_info)),function(i){

    pp <- pair_info$Pair_ID[i]
    ct <- pair_info$Cell_type[i]

    cat("GO:",pp,ct,"\n")

    z <- shared[Pair_ID==pp & Cell_type==ct]

    bg <- intersect(z$gene,go_annotated)
    fg <- intersect(z[Stable_shared==TRUE,gene],bg)

    N <- length(bg)
    n <- length(fg)

    if(n<5L) return(NULL)

    term_sets <- lapply(go_sets,intersect,y=bg)
    M <- lengths(term_sets)

    keep <- M>=10L & M<=500L

    term_sets <- term_sets[keep]
    M <- M[keep]

    if(!length(M)) return(NULL)

    k <- vapply(
      term_sets,function(g) as.integer(sum(g %in% fg)),
      integer(1)
    )

    res <- data.table(
      GO_ID=names(term_sets),
      Background_size=N,
      Shared_size=n,
      Term_size=as.integer(M),
      Overlap=as.integer(k),
      Fold_enrichment=(k/n)/(M/N),
      P=phyper(k-1,M,N-M,n,lower.tail=FALSE)
    )

    res[,FDR_local:=p.adjust(P,"BH")]

    meta <- pair_info[i,..PAIR]
    cbind(meta[rep(1L,nrow(res))],res)

  }),fill=TRUE)

  if(nrow(ora)>0){

    # Global correction before removing zero-overlap terms

    ora[,FDR_global:=p.adjust(P,"BH")]

    terms <- as.data.table(AnnotationDbi::select(
      GO.db,keys=unique(ora$GO_ID),
      keytype="GOID",columns="TERM"
    ))

    setnames(terms,"GOID","GO_ID")

    ora <- merge(
      ora,unique(terms[,.(GO_ID,TERM)]),
      by="GO_ID",all.x=TRUE
    )

    ora <- ora[Overlap>0]
    setorder(ora,Pair_ID,Cell_type,FDR_local,P)

    fwrite(ora,file.path(OUT,"21_shared_GO_BP_all.csv"))

    fwrite(ora[FDR_local<0.05],
           file.path(OUT,"22_shared_GO_BP_significant_local.csv"))

    fwrite(ora[FDR_global<0.05],
           file.path(OUT,"23_shared_GO_BP_significant_global.csv"))

    recurrent_go <- ora[FDR_local<0.05, .(
      N_pairs=uniqueN(Pair_ID),
      Median_FE=med(Fold_enrichment),
      Median_FDR=med(FDR_local)
    ),by=.(Cell_type,GO_ID,TERM)]

    setorder(recurrent_go,Cell_type,-N_pairs,-Median_FE)

    fwrite(recurrent_go,file.path(OUT,"24_recurrent_enriched_GO.csv"))
  }
}

# 18. Export concise final summary

cat("\n========== FINAL SUMMARY ==========\n")

final_summary <- copy(module_stats)

if(nrow(hk_seed)>0){

  hs <- hk_stats[, .(
    Cell_type,Module,
    HK_N_pairs=N_pairs,
    HK_excess_AB=Median_excess_AB,
    HK_excess_AB_FDR=FDR_excess_AB,
    HK_additional_gain=Median_gain_AB_max,
    HK_additional_gain_FDR=FDR_gain_AB_max
  )]

  final_summary <- merge(
    final_summary,hs,by=c("Cell_type","Module"),all.x=TRUE
  )
}

if(nrow(matched_seed)>0){

  bs <- matched_stats[, .(
    Cell_type,Module,
    Matched_N_pairs=N_pairs,
    Matched_excess_AB=Median_excess_AB,
    Matched_excess_AB_FDR=FDR_excess_AB,
    Matched_additional_gain=Median_gain_AB_max,
    Matched_additional_gain_FDR=FDR_gain_AB_max
  )]

  final_summary <- merge(
    final_summary,bs,by=c("Cell_type","Module"),all.x=TRUE
  )
}

final_summary[,Module:=factor(Module,levels=SET_ORDER)]
final_summary[,Cell_type:=factor(Cell_type,levels=CELL)]
setorder(final_summary,Cell_type,Module)

fwrite(final_summary,file.path(OUT,"25_FINAL_functional_summary.csv"))

capture.output(sessionInfo(),
  file=file.path(OUT,"sessionInfo.txt"))

cat("\n========== GENE SET COVERAGE ==========\n")
print(coverage)

cat("\n========== FUNCTIONAL PERTURBATION ==========\n")
print(final_summary)

cat("\n========== COMPLETED ==========\n")
cat("Tables:",OUT,"\n")
cat("Figures:",FIG,"\n")
