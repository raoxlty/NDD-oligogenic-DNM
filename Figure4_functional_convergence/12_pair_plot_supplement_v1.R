#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(Matrix);library(scales)})
BASE <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), '05_multihit_architecture/03_new_gene_pair/07_mutability_permutation')
INT <- file.path(BASE,'05_module_analysis/02_integrated_M01_M07_energy_v1')
MDIR <- file.path(BASE,'05_module_analysis/03_module_pair_permutation_energy_v1')
GDIR <- file.path(BASE,'04_pair_metrics/GO_BP_cosine')
NDIR <- file.path(BASE,'04_pair_metrics/STRING_network_distance/score400')
PERM <- file.path(BASE,'02_permutation')
OUT <- file.path(BASE,'06_paper_pair_supplement_energy_v1')
for(d in c('module_QC','module_case_sib','metric_case_sib','tables'))dir.create(file.path(OUT,d),recursive=TRUE,showWarnings=FALSE)
G <- c('ASD','DD','Sib'); MOD <- sprintf('M%02d',1:7)
FILL <- c(ASD='#F7D9D5',DD='#DAEEF4',Sib='#DCDCDC')
EDGE <- c(ASD='#F1877A',DD='#8AD1E4',Sib='#9B9B9B')
DARK <- c(ASD='#A84B37',DD='#377EA0',Sib='#555555')
TH <- theme_classic(base_size=12)+theme(plot.title=element_text(face='bold',size=13),axis.title=element_text(size=11),plot.margin=margin(10,12,10,10))
read <- function(f){if(!file.exists(f))stop('Missing file: ',f);fread(f)}
need <- function(x,cols){if(length(setdiff(cols,names(x))))stop('Missing columns: ',paste(setdiff(cols,names(x)),collapse=', '))}
savefig <- function(p,name,folder,w=6,h=4.5){f<-file.path(OUT,folder,name);ggsave(paste0(f,'.pdf'),p,width=w,height=h,units='in');ggsave(paste0(f,'.png'),p,width=w,height=h,units='in',dpi=350,bg='white');cat('Saved ',folder,'/',name,'\n',sep='')}
write <- function(x,name){fwrite(x,file.path(OUT,'tables',name),sep='\t')}
fmt_fdr <- function(x){ifelse(is.na(x),'NA',ifelse(x<.001,'<0.001',sprintf('%.3f',x)))}
# --------------------------------------------------------
# 1. Module QC (fixed 19,476-gene background)
# --------------------------------------------------------
master <- read(file.path(INT,'01_M01_M07_background_master.tsv'))
need(master,c('gene',MOD,'n_modules'));stopifnot(!anyDuplicated(master$gene),nrow(master)==19476L)
for(m in MOD)if(anyNA(master[[m]])||!all(master[[m]] %in% 0:1))stop('Invalid module flag: ',m)
if(any(master$n_modules!=rowSums(as.matrix(master[,..MOD]))))stop('Inconsistent module counts')
size <- data.table(module=MOD,n_genes=vapply(MOD,function(m)sum(master[[m]]),numeric(1)))
size[,fraction:=n_genes/nrow(master)]
size[,label:=sprintf('%s  (%d, %.1f%%)',module,n_genes,100*fraction)]
write(size,'QC_module_sizes.tsv')
p <- ggplot(size,aes(x=factor(module,levels=rev(MOD)),y=n_genes))+geom_col(fill='#A5B8C6',width=.72)+geom_text(aes(label=sprintf('%d (%.1f%%)',n_genes,100*fraction)),hjust=-.12,size=3.5)+coord_flip()+scale_y_continuous(expand=expansion(mult=c(0,.23)))+labs(title='Functional module sizes',subtitle=sprintf('Background: %s genes',format(nrow(master),big.mark=',')),x=NULL,y='Number of genes')+TH
savefig(p,'QC01_module_sizes','module_QC',6.2,4.4)
multi <- master[,.(n_genes=.N),by=n_modules][order(n_modules)]
write(multi,'QC_gene_module_multiplicity.tsv')
p <- ggplot(multi,aes(factor(n_modules),n_genes))+geom_col(fill='#A5B8C6',width=.7)+geom_text(aes(label=format(n_genes,big.mark=',')),vjust=-.35,size=3.4)+scale_y_continuous(expand=expansion(mult=c(0,.15)))+labs(title='Number of modules assigned per gene',subtitle='Zero means the gene is not annotated to any of M01-M07',x='Number of module assignments',y='Number of background genes')+TH
savefig(p,'QC02_genes_by_number_of_modules','module_QC',6.2,4.3)
ov <- read(file.path(INT,'03_module_overlap_matrix_long.tsv'))
need(ov,c('module1','module2','n_intersection','n_union','jaccard'))
ov[,`:=`(module1=factor(module1,levels=rev(MOD)),module2=factor(module2,levels=MOD))]
write(ov,'QC_module_overlap_all_pairs.tsv')
p <- ggplot(ov,aes(module2,module1,fill=jaccard))+geom_tile(colour='white',linewidth=.6)+geom_text(aes(label=sprintf('%.2f\n(n=%d)',jaccard,n_intersection)),size=2.9,lineheight=.9)+scale_fill_gradient(low='white',high='#7896AF',limits=c(0,1))+coord_fixed()+labs(title='Overlap among functional modules',subtitle='Cell: Jaccard index and shared genes (n)',x=NULL,y=NULL,fill='Jaccard')+theme_minimal(base_size=11)+theme(panel.grid=element_blank(),plot.title=element_text(face='bold'))
savefig(p,'QC03_module_overlap_Jaccard','module_QC',7.2,6.5)
cat('Module QC: assigned >=1:',sum(master$n_modules>0),'; assigned >=2:',sum(master$n_modules>1),'\n')
# --------------------------------------------------------
# 2. Module-pair observed case vs sibling: 28 exact tests per contrast
# --------------------------------------------------------
mi <- read(file.path(MDIR,'04_all_groups_module_pair_inference.tsv'))
need(mi,c('group','module1','module2','observed','n_patients','expected','oe','FDR_enrichment'))
stopifnot(nrow(mi)==84L,!anyDuplicated(mi[,.(group,module1,module2)]))
res <- rbindlist(lapply(c('ASD','DD'),function(gr){
  a <- mi[which(mi[['group']]==gr)]
  b <- mi[which(mi[['group']]=='Sib')]
  z <- merge(a[,.(module1,module2,case_n=observed,case_total=n_patients)],b[,.(module1,module2,sib_n=observed,sib_total=n_patients)],by=c('module1','module2'))
  stopifnot(nrow(z)==28L,all(z$case_n<=z$case_total),all(z$sib_n<=z$sib_total))
  z[,`:=`(case_group=gr,case_pct=100*case_n/case_total,sib_pct=100*sib_n/sib_total)]
  z[,`:=`(delta_pp=case_pct-sib_pct,OR=NA_real_,OR_low=NA_real_,OR_high=NA_real_,p_fisher=NA_real_)]
  for(i in seq_len(nrow(z))){
    xx <- z[i];tab <- matrix(c(xx$case_n,xx$case_total-xx$case_n,xx$sib_n,xx$sib_total-xx$sib_n),nrow=2,byrow=TRUE)
    ft <- fisher.test(tab,alternative='two.sided')
    z[i,`:=`(OR=unname(ft$estimate),OR_low=unname(ft$conf.int[1]),OR_high=unname(ft$conf.int[2]),p_fisher=ft$p.value)]
  }
  z[,FDR_fisher:=p.adjust(p_fisher,'BH')]
  z[]
}),use.names=TRUE)
setcolorder(res,c('case_group',setdiff(names(res),'case_group')))
write(res,'Module_pair_case_vs_Sib_Fisher_28pairs.tsv')
# Additional null-adjusted contrast (already available, do not recalculate)
contr <- read(file.path(MDIR,'05_ASD_DD_vs_Sib_module_pair_contrasts.tsv'))
write(contr,'Module_pair_case_vs_Sib_mutability_null_contrasts.tsv')
for(gr in c('ASD','DD')){
  z <- copy(res[which(res[['case_group']]==gr)])
  z[,pair:=paste(module1,module2,sep='-')];z[,pair:=factor(pair,levels=rev(z$pair))]
  long <- rbindlist(list(z[,.(pair,group=gr,pct=case_pct)],z[,.(pair,group='Sib',pct=sib_pct)]))
  long[,group:=factor(group,levels=c(gr,'Sib'))]
  # Unadjusted comparison, BH correction within the 28 tests for this case group
  stars <- ifelse(z$FDR_fisher<.001,'***',ifelse(z$FDR_fisher<.01,'**',ifelse(z$FDR_fisher<.05,'*','')))
  label_df <- data.frame(pair=z$pair,x=pmax(z$case_pct,z$sib_pct),label=stars)
  label_df <- label_df[nzchar(label_df$label),,drop=FALSE]
  max_x <- max(c(long$pct,1))
  p <- ggplot(long,aes(pct,pair,colour=group))+geom_segment(data=z,aes(x=case_pct,xend=sib_pct,y=pair,yend=pair),inherit.aes=FALSE,colour='#C8CCD0',linewidth=.65)+
    geom_point(size=2.5)+geom_text(data=label_df,aes(x=x+max_x*.035,y=pair,label=label),inherit.aes=FALSE,colour='#3C3C3C',size=3.6,hjust=0)+
    scale_colour_manual(values=DARK[c(gr,'Sib')])+scale_x_continuous(limits=c(0,max_x*1.2),expand=expansion(mult=c(0,.02)))+
    labs(title=paste(gr,'vs Sib | Observed module-pair prevalence'),subtitle='Two-sided Fisher exact test; BH-FDR across 28 module pairs',x='Individuals carrying the module pair (%)',y=NULL,colour=NULL,caption='* FDR <0.05; ** <0.01; *** <0.001. Descriptive observed-only comparison.')+
    TH+theme(legend.position='top',axis.text.y=element_text(size=8.5))
  savefig(p,paste0(gr,'_vs_Sib_module_pair_Fisher'),'module_case_sib',9.4,8.6)
}
# Mutability-null-adjusted module contrast from 100,000 permutations (distinct from direct Fisher).
for(gr in c('ASD','DD')){
  z <- copy(contr[which(as.character(contr[['contrast']])==paste0(gr,'_vs_Sib'))])
  need(z,c('module1','module2','excess_difference','FDR_excess','FDR_two_sided'))
  if(nrow(z)!=28L)stop('Expected 28 null-adjusted contrasts for ',gr)
  z[,`:=`(pair=paste(module1,module2,sep='-'),excess_pp=100*excess_difference)]
  setorder(z,excess_pp);z[,pair:=factor(pair,levels=pair)]
  z[,sig:=ifelse(FDR_two_sided<.001,'***',ifelse(FDR_two_sided<.01,'**',ifelse(FDR_two_sided<.05,'*','')))]
  p <- ggplot(z,aes(excess_pp,pair))+geom_vline(xintercept=0,colour='#B0B0B0',linetype='dashed')+
    geom_segment(aes(x=0,xend=excess_pp,y=pair,yend=pair),colour=EDGE[[gr]],linewidth=.65)+
    geom_point(colour=DARK[[gr]],size=2.1)+geom_text(aes(label=sig),nudge_x=max(abs(z$excess_pp))*.04,size=3.2)+
    labs(title=paste(gr,'vs Sib | Permutation-adjusted module contrasts'),
         subtitle='Observed case-Sib difference minus mutability-null expected difference',
         x='Excess proportion difference (percentage points)',y=NULL,
         caption='* FDR <0.05; ** <0.01; *** <0.001 (two-sided BH). Exact results in TSV.')+
    TH+theme(axis.text.y=element_text(size=8.5))
  savefig(p,paste0(gr,'_vs_Sib_module_pairs_null_adjusted'),'module_case_sib',8.3,8.2)
}
# --------------------------------------------------------
# 3. Per-person observed GO and STRING inverse-distance
#    Essential: the prior 01_observed tables contain cohort means, NOT per-person scores.
# --------------------------------------------------------
obs <- read(file.path(PERM,'04_observed_multihit_edges.tsv'))
need(obs,c('group','person_key','gene'))
pat <- read(file.path(PERM,'04_multihit_patients.tsv'))
need(pat,c('group','person_key','n_hit'))
setorder(obs,group,person_key);setorder(pat,group,person_key)
if(nrow(obs)!=sum(pat$n_hit))stop('Observed hit count differs from 04_multihit_patients.tsv')
hit_check <- obs[,.(n_hit_obs=.N),by=.(group,person_key)]
hit_check <- merge(pat[,.(group,person_key,n_hit)],hit_check,by=c('group','person_key'))
if(nrow(hit_check)!=nrow(pat)||any(hit_check$n_hit!=hit_check$n_hit_obs))stop('Observed per-person hit counts mismatch')
# GO reference is L2-normalized sparse IDF-weighted GO BP matrix.
go_ref <- readRDS(file.path(BASE,'03_pair_reference/GO_BP/01_GO_BP_reference.rds'))
W <- go_ref$matrix;annot <- as.logical(go_ref$annotated)
stopifnot(inherits(W,'sparseMatrix'),nrow(W)==length(go_ref$genes),length(annot)==nrow(W))
go_id <- setNames(seq_along(go_ref$genes),go_ref$genes)
# STRING raw shortest-path matrix: 255=unreachable, 0=self (excluded).
dref <- readRDS(file.path(NDIR,'01_shortest_path_raw_matrix.rds'))
D <- dref$matrix; dm <- as.logical(dref$mapped)
stopifnot(is.raw(D),nrow(D)==length(dref$genes),identical(as.integer(dref$threshold),400L))
d_id <- setNames(seq_along(dref$genes),dref$genes)
if(anyNA(go_id[obs$gene])||anyNA(d_id[obs$gene]))stop('Some observed genes missing from GO/STRING reference')
# Calculate all observed within-person pairs; retain repeated hit events as in 08B and 10 scripts.
patients <- split(obs,interaction(obs$group,obs$person_key,drop=TRUE,lex.order=TRUE))
all_gene_pairs <- rbindlist(lapply(patients,function(x){
  if(nrow(x)<2L)return(NULL)
  ij <- combn(seq_len(nrow(x)),2L)
  data.table(group=as.character(x$group[1]),person_key=x$person_key[1],gene1=x$gene[ij[1,]],gene2=x$gene[ij[2,]])
}),use.names=TRUE)
if(!nrow(all_gene_pairs))stop('No observed gene pairs')
g1 <- unname(go_id[all_gene_pairs$gene1]);g2 <- unname(go_id[all_gene_pairs$gene2])
go_score <- rep(NA_real_,nrow(all_gene_pairs));ok <- which(annot[g1]&annot[g2])
for(i in seq.int(1L,length(ok),by=10000L)){
  ix <- ok[seq.int(i,min(i+9999L,length(ok)))]
  go_score[ix] <- Matrix::rowSums(W[g1[ix],,drop=FALSE]*W[g2[ix],,drop=FALSE])
}
go_score[is.finite(go_score)] <- pmin(1,pmax(0,go_score[is.finite(go_score)]))
a <- unname(d_id[all_gene_pairs$gene1]);b <- unname(d_id[all_gene_pairs$gene2])
d_step <- as.integer(D[cbind(a,b)]);eval <- dm[a]&dm[b]&a!=b
inv <- rep(NA_real_,length(a));inv[eval] <- 0
reached <- eval&d_step>=1L&d_step<255L
inv[reached] <- 1/d_step[reached]
all_gene_pairs[,`:=`(go_cosine=go_score,inverse_distance=inv)]
perperson <- all_gene_pairs[,.(patient_mean_GO=if(all(is.na(go_cosine))) NA_real_ else mean(go_cosine,na.rm=TRUE),
    patient_inverse_distance=if(all(is.na(inverse_distance))) NA_real_ else mean(inverse_distance,na.rm=TRUE),
    n_pairs=.N,n_GO_evaluable=sum(is.finite(go_cosine)),n_STRING_evaluable=sum(is.finite(inverse_distance))),by=.(group,person_key)]
perperson <- merge(pat[,.(group,person_key,n_hit)],perperson,by=c('group','person_key'),all.x=TRUE)
if(anyNA(perperson$n_pairs))stop('Missing per-person pairs')
write(perperson,'Observed_patient_GO_STRING_distance_metrics.tsv')
# Validate per-person mean matches the original pipeline cohort summary
original_go <- read(file.path(GDIR,'01_observed_GO_BP_cosine.tsv'))
original_dist <- read(file.path(NDIR,'02_observed_network_distance.tsv'))
for(gr in G){
  x <- perperson[which(perperson[['group']]==gr)]
  a <- original_go[which(original_go[['group']]==gr)]
  b <- original_dist[which(original_dist[['group']]==gr)]
  if(nrow(a)!=1L||nrow(b)!=1L)stop('Observed cohort summary missing for ',gr)
  if(abs(mean(x$patient_mean_GO,na.rm=TRUE)-a$patient_mean_GO)>1e-6)stop('GO aggregation mismatch: ',gr)
  if(abs(mean(x$patient_inverse_distance,na.rm=TRUE)-b$patient_inverse_distance)>1e-6)stop('STRING inverse-distance aggregation mismatch: ',gr)
}
cat('Observed per-person scores agree with original cohort summaries.\n')
# --------------------------------------------------------
# 4. Case vs sibling continuous score comparisons
# --------------------------------------------------------
metric_info <- data.table(metric=c('patient_mean_GO','patient_inverse_distance'),short=c('GO','STRING_distance'),
                          xlab=c('Mean within-patient GO BP cosine similarity','Mean inverse shortest-path distance (STRING score >= 400)'))
stat <- list()
for(m in metric_info$metric)for(gr in c('ASD','DD')){
  sub <- copy(perperson[perperson[['group']] %in% c(gr,'Sib') & is.finite(perperson[[m]])])
  v1 <- sub[which(sub[['group']]==gr)][[m]];v0 <- sub[which(sub[['group']]=='Sib')][[m]]
  if(length(v1)<2L||length(v0)<2L)stop('Insufficient evaluable patients ',m,' ',gr)
  wt <- wilcox.test(v1,v0,alternative='two.sided',exact=FALSE)
  # n_hit-adjusted linear model: exploratory sensitivity analysis, not causal adjustment.
  sub[,is_case:=as.integer(group==gr)]
  fit <- lm(reformulate(c('is_case','n_hit'),response=m),data=sub)
  cf <- coef(summary(fit))
  stat[[length(stat)+1L]] <- data.table(metric=m,contrast=paste0(gr,'_vs_Sib'),case_group=gr,
    n_case=length(v1),n_sib=length(v0),case_mean=mean(v1),sib_mean=mean(v0),case_median=median(v1),sib_median=median(v0),
    mean_difference=mean(v1)-mean(v0),median_difference=median(v1)-median(v0),
    p_wilcox=wt$p.value,lm_n_hit_coef=cf['is_case','Estimate'],lm_n_hit_p=cf['is_case','Pr(>|t|)'])
}
stat <- rbindlist(stat)
stat[,FDR_wilcox:=p.adjust(p_wilcox,'BH')]
stat[,FDR_lm_n_hit:=p.adjust(lm_n_hit_p,'BH')]
write(stat,'Observed_case_vs_Sib_GO_STRING_distance_tests.tsv')
for(k in seq_len(nrow(metric_info))){
  m <- metric_info$metric[k];tag<-metric_info$short[k]
  for(gr in c('ASD','DD')){
    sub <- copy(perperson[perperson[['group']] %in% c(gr,'Sib') & is.finite(perperson[[m]])])
    sub[,group:=factor(group,levels=c(gr,'Sib'))]
    rr <- stat[which(stat[['metric']]==m & stat[['case_group']]==gr)]
    subtitle <- sprintf('Wilcoxon BH-FDR %s  |  %s n=%d; Sib n=%d',fmt_fdr(rr$FDR_wilcox),gr,rr$n_case,rr$n_sib)
    is_go <- identical(tag,'GO')
    p <- ggplot(sub,aes(x=group,y=.data[[m]],fill=group))+
      geom_violin(width=.70,alpha=.72,trim=TRUE,colour=NA,adjust=1.3)+
      geom_boxplot(width=.19,outlier.shape=NA,fill='white',colour='#464646',linewidth=.5)+
      scale_fill_manual(values=FILL[c(gr,'Sib')],drop=FALSE)+
      labs(title=paste(gr,'vs Sib |',if(is_go)'GO BP similarity' else 'STRING network proximity'),
           subtitle=subtitle,x=NULL,
           y=if(is_go)'Mean GO BP cosine similarity' else 'Mean inverse shortest-path proximity')+
      TH+theme(legend.position='none',plot.title=element_text(face='bold',size=12),
               plot.subtitle=element_text(size=9),axis.title.y=element_text(size=10),
               plot.margin=margin(9,12,9,12))
    # GO has rare high-valued individuals: zoom the displayed axis, without filtering values.
    # Wilcoxon and LM tests above use all original observations.
    if(is_go) p <- p+coord_cartesian(ylim=c(0,0.15))+scale_y_continuous(breaks=seq(0,0.15,0.03))
    savefig(p,paste0(gr,'_vs_Sib_',tag,'_violin'),'metric_case_sib',6.2,4.6)
  }
}
# Summary plot: separate metrics in distinct files rather than mixing different scales
cat('\n--- Direct module case vs Sib significant pairs (BH-FDR < .05) ---\n')
print(res[,.(n_sig=sum(FDR_fisher<.05)),by=case_group])
cat('\n--- Patient-level GO / STRING distance comparisons ---\n');print(stat)
cat('\nDONE: ',OUT,'\n',sep='')
