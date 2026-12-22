# Reconstructed aggregation bridge; compare against archived summary CSVs.
library(data.table)
root <- Sys.getenv('VIRTUAL_KO_ROOT', unset=getwd())
base <- file.path(root,'summary/16pair_paired_KO')
out <- file.path(base,'expression5000')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(any(file.exists(file.path(out,c("02_gene_distances_wide.csv","03_global_metrics_seed.csv","04_paired_comparison_seed.csv","05_pair_level_summary.csv"))))) stop("Archive existing summary CSVs before running reconstructed aggregation.")
m <- fread(file.path(base,'task_manifest.csv'))
sc <- intersect(c('Seed','seed','Seed_ID','Seed_Value'),names(m))[1]
stopifnot(!is.na(sc)); if(sc!='Seed') setnames(m,sc,'Seed')
id <- c('Pair_ID','Gene_A','Gene_B','Cell_type','Seed'); pair <- head(id,-1)
stopifnot(nrow(m)==310L,!anyDuplicated(m[,..id]))
d <- rbindlist(lapply(seq_len(nrow(m)),function(i){
 t <- m[i]; f <- file.path(root,'result/16pair_paired_KO/batch_expression5000',t$Pair_ID,t$Cell_type,paste0('seed_',t$Seed),'all_gene_distances.csv')
 z <- fread(f); stopifnot(!anyDuplicated(z[,.(gene,Condition)]))
 z <- dcast(z,gene~Condition,value.var='distance')
 z <- z[!gene %in% c(t$Gene_A,t$Gene_B)]
 stopifnot(nrow(z)==4998L,all(is.finite(as.matrix(z[,.(A_KO,B_KO,AB_DKO)]))))
 cbind(t[rep(1L,nrow(z)),..id],z)
}))
pct <- function(x) (frank(x,ties.method='average')-1)/(length(x)-1)
d[,`:=`(Rank_A=pct(A_KO),Rank_B=pct(B_KO),Rank_AB=pct(AB_DKO)),by=id]
d[,Rank_gain:=Rank_AB-pmax(Rank_A,Rank_B)]
fwrite(d,file.path(out,'02_gene_distances_wide.csv'))
metric <- function(x) list(Mean=mean(x),Median=median(x),RMS=sqrt(mean(x^2)),SD=sd(x),P90=quantile(x,.9),P95=quantile(x,.95),P99=quantile(x,.99),Total=sum(x))
l <- melt(d,id.vars=c(id,'gene'),measure.vars=c('A_KO','B_KO','AB_DKO'),variable.name='Condition',value.name='distance')
g <- l[,metric(distance),by=c(id,'Condition')]
fwrite(g,file.path(out,'03_global_metrics_seed.csv'))
s <- melt(g,id.vars=c(id,'Condition'),variable.name='Metric',value.name='Value')
s <- dcast(s,Pair_ID+Gene_A+Gene_B+Cell_type+Seed+Metric~Condition,value.var='Value')
s[,Max_SKO:=pmax(A_KO,B_KO)]; s[,`:=`(Ratio_max=AB_DKO/Max_SKO,DKO_gt_both=AB_DKO>Max_SKO)]
fwrite(s,file.path(out,'04_paired_comparison_seed.csv'))
p <- s[,.(N_seeds=uniqueN(Seed),Mean_A=mean(A_KO),Mean_B=mean(B_KO),Mean_AB=mean(AB_DKO),Median_ratio_max=median(Ratio_max),Ratio_Q25=quantile(Ratio_max,.25),Ratio_Q75=quantile(Ratio_max,.75),N_DKO_gt_both=sum(DKO_gt_both),Prop_DKO_gt_both=mean(DKO_gt_both)),by=c(pair,'Metric')]
fwrite(p,file.path(out,'05_pair_level_summary.csv'))
