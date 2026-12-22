#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(scales)})
root <- Sys.getenv("VIRTUAL_KO_ROOT", unset = getwd())
args <- commandArgs(TRUE); if(length(args)) root <- args[1]
src <- file.path(root,'summary/16pair_paired_KO/expression5000')
out <- file.path(root,'figure/16pair_paired_KO/expression5000/publication_figures_v4')
for(x in c('Main','Supplement','Tables')) dir.create(file.path(out,x),recursive=TRUE,showWarnings=FALSE)
read <- function(f,...) fread(file.path(src,f),...)
write <- function(x,f) fwrite(x,file.path(out,'Tables',f))
cols <- c('A KO'='#91AEC3','B KO'='#4479A4','DKO'='#C66B43')
cell <- c('NPC','EX_cor'); sets <- c(sprintf('M%02d',1:7),'ASD risk','DD risk','HK')
ids <- c('Pair_ID','Gene_A','Gene_B','Cell_type'); sid <- c(ids,'Seed')
med <- function(x) median(x,na.rm=TRUE)
wp <- function(x,mu=0) {x<-x[is.finite(x)]; if(length(x)<3) return(NA_real_); if(all(x==mu)) return(1); wilcox.test(x,mu=mu,exact=FALSE)$p.value}
base <- theme_classic(base_size=10,base_family='sans')+theme(axis.text=element_text(colour='black'),axis.title=element_text(colour='black'),strip.background=element_blank(),strip.text=element_text(face='bold',size=11),legend.position='top',legend.title=element_text(size=9),panel.spacing=grid::unit(1.7,'lines'),plot.margin=margin(7,10,7,7),axis.line=element_line(linewidth=.45),axis.ticks=element_line(linewidth=.4))
save <- function(p,n,w,h,folder='Main') {p<-p+base; f<-file.path(out,folder,n); ggsave(paste0(f,'.pdf'),p,width=w,height=h,device=cairo_pdf); ggsave(paste0(f,'.png'),p,width=w,height=h,dpi=600,bg='white'); message(n)}
ko_scale <- function() scale_colour_manual(values=cols,drop=FALSE)
ko_fill <- function() scale_fill_manual(values=cols,drop=FALSE)
# Read only necessary columns, no network reconstruction.
d <- read('02_gene_distances_wide.csv',select=c(sid,'gene','A_KO','B_KO','AB_DKO'))
stopifnot(all(is.finite(d$A_KO)),all(is.finite(d$B_KO)),all(is.finite(d$AB_DKO)))
d <- d[gene!=Gene_A & gene!=Gene_B]; qc <- d[,.N,by=sid]; stopifnot(nrow(qc)==310,all(qc$N==4998),all(qc[,.N,by=ids]$N==10))
labels <- unique(d[,..ids]); setorder(labels,Pair_ID); pair_levels <- unique(paste(labels$Gene_A,labels$Gene_B,sep=' / '))
prep <- function(x) {x[,Cell_type:=factor(Cell_type,levels=cell)]; x[,Pair:=factor(paste(Gene_A,Gene_B,sep=' / '),levels=rev(pair_levels))]; if('Module'%in%names(x)) x[,Module:=factor(fifelse(Module=='Housekeeping','HK',gsub('_',' ',Module)),levels=sets)]; x}
long3 <- function(x,vars,keep) {z<-melt(x,id.vars=keep,measure.vars=vars,variable.name='KO',value.name='Value'); z[,KO:=factor(KO,levels=vars,labels=names(cols))]; z}
# B: raw distance, pair is the statistical unit; scale display by a fixed constant only.
g <- d[,.(A=mean(A_KO),B=mean(B_KO),AB=mean(AB_DKO)),by=sid]
g[,`:=`(Ratio=AB/pmax(A,B),Weak=pmin(A,B)/pmax(A,B),Strong=1)]
gp <- prep(g[,lapply(.SD,med),by=ids,.SDcols=c('A','B','AB','Ratio','Weak','Strong')])
st <- gp[,.(Comparison=c('DKO vs A KO','DKO vs B KO'),P=c(wp(AB-A),wp(AB-B)),N=.N),by=Cell_type]; st[,FDR:=p.adjust(P,'BH')]; write(st,'B_global_tests.csv'); write(gp,'B_global_pair.csv')
b <- long3(gp,c('A','B','AB'),c(ids,'Pair')); b[,Value:=Value*1e9]
ann <- st[,.(Label=paste(sprintf('%s: FDR = %.3g',Comparison,FDR),collapse='\n')),by=Cell_type]; ann[,KO:=factor('B KO',levels=names(cols))]
p <- ggplot(b,aes(KO,Value))+geom_line(aes(group=Pair),colour='grey75',linewidth=.4)+geom_point(aes(colour=KO),size=2,alpha=.85)+stat_summary(fun=median,geom='crossbar',width=.45,linewidth=.45,colour='black')+geom_text(data=ann,aes(KO,Inf,label=Label),inherit.aes=FALSE,vjust=1.2,size=2.8)+facet_wrap(~Cell_type,scales='free_y')+ko_scale()+scale_y_continuous(expand=expansion(mult=c(.04,.25)))+labs(x=NULL,y=expression('Mean perturbation distance ('*10^{-9}*')'))+guides(colour='none')
save(p,'B_global_raw',6.8,3.6)
# C: empirical CDF evaluated on a common raw-distance grid within each cell type.
# Exact pair/seed weights; log-spaced evaluation grid preserves the lower tail.
curves <- rbindlist(lapply(cell,function(ct){z<-d[Cell_type==ct]; v<-unlist(z[,.(A_KO,B_KO,AB_DKO)],use.names=FALSE); hi<-max(v); lo<-min(v[v>0]); grid<-sort(unique(c(0,exp(seq(log(lo),log(hi),length.out=650)),hi))); z[,.(Distance=rep(grid,3),KO=rep(names(cols),each=length(grid)),CDF=c(ecdf(A_KO)(grid),ecdf(B_KO)(grid),ecdf(AB_DKO)(grid))),by=sid]}))
cp <- prep(curves[,.(CDF=mean(CDF)),by=c(ids,'Distance','KO')]); cp[,KO:=factor(KO,levels=names(cols))]; co<-cp[,.(CDF=mean(CDF)),by=.(Cell_type,Distance,KO)]
# Log10 display only; ECDF calculated from untransformed distances.
ecplot <- function(z,fac) ggplot(z,aes(log10(Distance+1e-12),CDF,colour=KO))+geom_line(linewidth=.65)+fac+ko_scale()+scale_y_continuous(labels=label_percent(),limits=c(0,1))+scale_x_continuous(breaks=seq(-12,0,2))+labs(x=expression(log[10]*'(distance + '*10^{-12}*')'),y='Cumulative fraction of genes',colour=NULL)
save(ecplot(co,facet_wrap(~Cell_type)),'C_overall_ECDF',6.8,3.5)
for(ct in cell) save(ecplot(cp[Cell_type==ct],facet_wrap(~Pair,ncol=4)),paste0('S01_pair_ECDF_',ct),10,8,'Supplement')
write(co,'C_overall_ECDF.csv'); write(cp,'C_pair_ECDF.csv'); rm(curves,cp,co); gc()
# D: use existing seed-aggregated overlap results, preserving original top-k definition.
ov<-prep(read('gene_level_comparison/04_overlap_pair.csv')); ov5<-ov[abs(Top_pct-.05)<1e-8]
compcols<-c('Shared'='#B5B5B5','A only'='#91AEC3','B only'='#4479A4','DKO only'='#C66B43')
comp<-function(z){q<-melt(z,id.vars=c(ids,'Pair','Top_pct'),measure.vars=c('Shared','A_only','B_only','DKO_only'),variable.name='Group',value.name='Fraction'); q[,Group:=factor(Group,levels=c('Shared','A_only','B_only','DKO_only'),labels=names(compcols))]; q}
p<-ggplot(comp(ov5),aes(Fraction,Pair,fill=Group))+geom_col(width=.77,position=position_stack(reverse=TRUE))+facet_wrap(~Cell_type)+scale_fill_manual(values=compcols)+scale_x_continuous(labels=label_percent(),breaks=c(0,.25,.5,.75,1),expand=expansion(mult=c(.015,.025)))+scale_y_discrete(drop=FALSE)+labs(x='Composition of top 5% DKO genes',y=NULL,fill=NULL)
save(p,'D_top5_composition',8.5,5.1)
# F: unlogged distance ratio and computational IUT.
ratio_scale<-function() scale_fill_gradient2(low='#4479A4',mid='#FFFFFF',high='#C66B43',midpoint=1,breaks=c(.5,.75,1,1.25,1.5,1.75,2),name='DKO / stronger SKO',na.value='#F5F5F5')
heat<-function(z,value,mark=NULL,fillscale){p<-ggplot(z,aes(Module,Pair,fill=.data[[value]]))+geom_tile(colour='white',linewidth=.35)+facet_wrap(~Cell_type)+scale_y_discrete(drop=FALSE)+fillscale+labs(x=NULL,y=NULL); if(!is.null(mark)) p<-p+geom_point(data=z[get(mark)>=8],size=.9,colour='black'); p+theme(axis.text.x=element_text(angle=45,hjust=1),legend.position='right')}
# save() applies common theme last; set heatmap-specific theme after common theme by helper below.
heat_save<-function(p,n,w=9,h=5.2,folder='Supplement'){p<-p+base+theme(axis.text.x=element_text(angle=45,hjust=1),legend.position='right',legend.title=element_text(size=9)); f<-file.path(out,folder,n); ggsave(paste0(f,'.pdf'),p,width=w,height=h,device=cairo_pdf); ggsave(paste0(f,'.png'),p,width=w,height=h,dpi=600,bg='white')}
# Complete missing pair/cell rows as NA (not zero).
complete_heat<-function(z){grid<-CJ(Cell_type=factor(cell,levels=cell),Pair=factor(rev(pair_levels),levels=rev(pair_levels)),Module=factor(levels(droplevels(z$Module)),levels=sets)); merge(grid,z,by=c('Cell_type','Pair','Module'),all.x=TRUE,sort=FALSE)}
# Pair-specific computational inference: exact signed-rank sign enumeration.
# Conditional on independent random runs and symmetric paired differences under the null.
exact_signed <- function(x, alternative='greater') {
  stopifnot(all(is.finite(x))); x <- x[x!=0]; n <- length(x); if(!n) return(1)
  r <- rank(abs(x),ties.method='average'); obs <- sum(r[x>0]); null <- 0
  for(v in r) null <- c(null,null+v)
  if(alternative=='greater') mean(null>=obs) else min(1,2*min(mean(null>=obs),mean(null<=obs)))
}
ms0 <- read('functional_perturbation/11_module_seed.csv')
stopifnot(nrow(ms0)==3100L,all(ms0[,.N,by=c(ids,'Module')]$N==10L),!anyDuplicated(ms0[,c(sid,'Module'),with=FALSE]))
pt <- ms0[,.(N_seeds=.N,N_genes=med(N_genes),Median_A=med(Mean_A),Median_B=med(Mean_B),Median_DKO=med(Mean_AB),Ratio_A=med(Ratio_AB_A),Ratio_B=med(Ratio_AB_B),Ratio_max=med(Ratio_max),Ratio_Q25=quantile(Ratio_max,.25),Ratio_Q75=quantile(Ratio_max,.75),P_A=exact_signed(Mean_AB-Mean_A),P_B=exact_signed(Mean_AB-Mean_B),N_enhanced=sum(Mean_AB>pmax(Mean_A,Mean_B))),by=c(ids,'Module')]
# Primary family: 31 pair-cell combinations x 9 non-HK sets.
pt <- pt[!Module %in% c('HK','Housekeeping')]
stopifnot(nrow(pt)==279L)
pt[,P_both:=pmax(P_A,P_B)]; pt[,FDR_both:=p.adjust(P_both,'BH')]; pt[,FDR_A:=p.adjust(P_A,'BH')]; pt[,FDR_B:=p.adjust(P_B,'BH')]
write(pt,'F_pair_functional_tests.csv'); write(ms0[!Module %in% c('HK','Housekeeping')],'F_pair_functional_seed.csv')
stars <- function(p) fcase(p<.001,'***',p<.01,'**',p<.05,'*',default='')
ptplot <- prep(copy(pt)); ptplot[,Stars:=stars(FDR_both)]
fdr_heat <- function(z) {q<-complete_heat(z); heat(q,'Ratio_max',NULL,ratio_scale())+geom_text(data=q[!is.na(Stars)&Stars!=''],aes(label=Stars),size=3.1,colour='black',vjust=.65)+labs(caption='Computational IUT FDR: * < 0.05; ** < 0.01; *** < 0.001.')}
# F/G: same geometry, order and colors; one point per pair.
m<-prep(read('functional_perturbation/12_module_pair.csv')); mt<-prep(read('functional_perturbation/19_matched_background_pair.csv'))
box3<-function(z,vars,ref,y){q<-long3(z,vars,c(ids,'Pair','Module')); ggplot(q,aes(Module,Value,colour=KO))+geom_hline(yintercept=ref,linetype=2,colour='grey60',linewidth=.4)+geom_boxplot(aes(group=interaction(Module,KO)),position=position_dodge(.78),width=.65,outlier.shape=NA,linewidth=.45)+geom_point(position=position_jitterdodge(jitter.width=.12,dodge.width=.78,seed=101),size=1.15,alpha=.72)+facet_wrap(~Cell_type)+ko_scale()+scale_x_discrete(drop=FALSE)+labs(x=NULL,y=y,colour=NULL)+theme(axis.text.x=element_text(angle=45,hjust=1))}
# Rotated x labels retained; legend above.
box_save<-function(p,n,folder='Main',w=11,h=4){p<-p+base+theme(axis.text.x=element_text(angle=45,hjust=1)); f<-file.path(out,folder,n); ggsave(paste0(f,'.pdf'),p,width=w,height=h,device=cairo_pdf); ggsave(paste0(f,'.png'),p,width=w,height=h,dpi=600,bg='white')}
# E: DKO-only preferential perturbation, one median across seeds per pair.
# No DKO-versus-SKO rank or percentile tests.
e <- mt[is.finite(Excess_AB)]
stopifnot(!anyDuplicated(e[,c(ids,'Module'),with=FALSE]))
et <- e[,.(N_pairs=.N,Median=med(Excess_AB),Q25=quantile(Excess_AB,.25),Q75=quantile(Excess_AB,.75),P=wp(Excess_AB,0),Y=max(Excess_AB)+.018),by=.(Cell_type,Module)]
stopifnot(nrow(et)==20L)
et[,FDR:=p.adjust(P,'BH')]; et[,Stars:=stars(FDR)]
write(e,'E_matched_pair.csv'); write(et,'E_DKO_matched_tests.csv')
write(read('functional_perturbation/18_matched_background_seed.csv'),'E_matched_seed.csv')
p <- ggplot(e,aes(Module,Excess_AB))+geom_hline(yintercept=0,linetype=2,colour='grey60',linewidth=.4)+geom_boxplot(width=.52,outlier.shape=NA,colour=cols[['DKO']],fill='white',linewidth=.5)+geom_point(position=position_jitter(width=.12,seed=101),colour=cols[['DKO']],size=1.5,alpha=.78)+geom_text(data=et[Stars!=''],aes(Module,Y,label=Stars),inherit.aes=FALSE,size=3.5)+facet_wrap(~Cell_type)+scale_x_discrete(drop=FALSE)+scale_y_continuous(expand=expansion(mult=c(.06,.12)))+labs(x=NULL,y='Perturbation percentile excess',caption='Two-sided Wilcoxon tests vs 0; BH across 20 tests. * < 0.05; ** < 0.01; *** < 0.001.')
box_save(p,'E_DKO_preferential_perturbation',w=9,h=4)
heat_save(fdr_heat(ptplot),'F_functional_ratio_FDR',folder='Main')
# Supplement: descriptive profiles under all three conditions.
box_save(box3(m,c('Pct_A','Pct_B','Pct_AB'),.5,'Mean perturbation percentile'),'S11_all_gene_set_percentiles','Supplement')
box_save(box3(mt,c('Excess_A','Excess_B','Excess_AB'),0,'Perturbation percentile excess'),'S12_all_gene_set_matched','Supplement')
# Supplement: stronger-SKO reference, per-pair seed IQR and robustness.
r<-long3(gp,c('Weak','Strong','Ratio'),c(ids,'Pair')); r[,KO:=factor(KO,levels=names(cols),labels=c('Weaker SKO','Stronger SKO','DKO'))]
save(ggplot(r,aes(KO,Value))+geom_hline(yintercept=1,linetype=2,colour='grey60')+geom_line(aes(group=Pair),colour='grey75')+geom_point(aes(colour=KO),size=1.8)+scale_colour_manual(values=unname(cols))+facet_wrap(~Cell_type)+labs(x=NULL,y='Distance / stronger SKO')+guides(colour='none'),'S02_stronger_reference',6.8,3.5,'Supplement')
forest<-prep(g[,.(Ratio=med(Ratio),Lo=quantile(Ratio,.25),Hi=quantile(Ratio,.75),N=sum(Ratio>1)),by=ids]); write(forest,'S03_global_ratio_IQR.csv')
save(ggplot(forest,aes(Ratio,Pair))+geom_vline(xintercept=1,linetype=2,colour='grey60')+geom_segment(aes(x=Lo,xend=Hi,yend=Pair),colour='#4479A4')+geom_point(colour='#C66B43',size=2)+facet_wrap(~Cell_type)+scale_y_discrete(drop=FALSE)+labs(x='DKO / stronger SKO (median and seed IQR)',y=NULL),'S03_pair_forest',8,5,'Supplement')
metrics<-prep(read('04_paired_comparison_seed.csv')); ms<-metrics[,.(Ratio=med(Ratio_max),N=sum(DKO_gt_both)),by=c(ids,'Pair','Metric')]
ms[,Metric:=factor(Metric,levels=intersect(c('Mean','Median','RMS','SD','P90','P95','P99','Total'),unique(Metric)))];
save(ggplot(ms,aes(Metric,Ratio))+geom_hline(yintercept=1,linetype=2,colour='grey60')+geom_boxplot(outlier.shape=NA,width=.55)+geom_point(position=position_jitter(width=.12,seed=101),size=1.2,colour='#4479A4')+facet_wrap(~Cell_type)+labs(x=NULL,y='DKO / stronger SKO'),'S04_metric_sensitivity',7,3.7,'Supplement')
seedp<-prep(g); seedp[,Seed:=factor(Seed)]; save(ggplot(seedp,aes(Seed,Ratio,group=Pair))+geom_hline(yintercept=1,linetype=2,colour='grey60')+geom_line(colour='grey65',alpha=.7)+geom_point(size=.8,colour='#4479A4')+facet_wrap(~Cell_type)+labs(x='Random seed',y='DKO / stronger SKO'),'S05_seed_reproducibility',7,3.7,'Supplement')
heat_save(ggplot(ms,aes(Metric,Pair,fill=N))+geom_tile(colour='white')+facet_wrap(~Cell_type)+scale_fill_gradient(low='white',high='#4479A4',limits=c(0,10),name='Runs with DKO > both SKOs',na.value='#F5F5F5')+scale_y_discrete(drop=FALSE)+labs(x=NULL,y=NULL),'S06_seed_consistency',8,5)
# Correlation and Jaccard heatmaps, same pair order.
cor<-prep(read('gene_level_comparison/02_correlation_pair.csv'))
metric_heat<-function(z,vars,labs0,legend){q<-melt(z,id.vars=c(ids,'Pair'),measure.vars=vars,variable.name='Metric',value.name='Value'); q[,Metric:=factor(Metric,levels=vars,labels=labs0)]; ggplot(q,aes(Metric,Pair,fill=Value))+geom_tile(colour='white')+facet_wrap(~Cell_type)+scale_y_discrete(drop=FALSE)+scale_fill_gradient(low='white',high='#4479A4',limits=c(if(legend=='Spearman rho') -1 else 0,1),name=legend,na.value='#F5F5F5')+labs(x=NULL,y=NULL)}
heat_save(metric_heat(cor,c('Cor_A_B','Cor_AB_A','Cor_AB_B'),c('A vs B','DKO vs A','DKO vs B'),'Spearman rho'),'S08_profile_correlation',7,5)
heat_save(metric_heat(ov5,c('Jaccard_A_B','Jaccard_AB_A','Jaccard_AB_B','Jaccard_AB_Union'),c('A vs B','DKO vs A','DKO vs B','DKO vs SKO union'),'Jaccard index'),'S09_top5_Jaccard',8,5)
ov[,Threshold:=factor(Top_pct,levels=c(.01,.05,.10),labels=c('Top 1%','Top 5%','Top 10%'))]
save(ggplot(ov,aes(Threshold,DKO_only,group=Pair))+geom_line(colour='grey75')+geom_point(colour='#C66B43',size=1.3)+facet_wrap(~Cell_type)+scale_y_continuous(labels=label_percent())+labs(x=NULL,y='DKO-only fraction'),'S10_threshold_sensitivity',6.8,3.5,'Supplement')
for(t in c(.01,.10)){save(ggplot(comp(ov[abs(Top_pct-t)<1e-8]),aes(Fraction,Pair,fill=Group))+geom_col(width=.77,position=position_stack(reverse=TRUE))+facet_wrap(~Cell_type)+scale_fill_manual(values=compcols)+scale_x_continuous(labels=label_percent(),expand=c(0,0))+scale_y_discrete(drop=FALSE)+labs(x=paste0('Composition of top ',t*100,'% DKO genes'),y=NULL),paste0('S10_composition_top',t*100),8.5,5.1,'Supplement')}
# Functional supplementary magnitude summary (descriptive).
box_save(ggplot(m[Module!='HK'],aes(Module,Ratio_max))+geom_hline(yintercept=1,linetype=2,colour='grey60')+geom_boxplot(outlier.shape=NA,width=.55)+geom_point(position=position_jitter(width=.12,seed=101),size=1.3,colour='#C66B43')+facet_wrap(~Cell_type)+labs(x=NULL,y='DKO / stronger SKO'),'S13_functional_ratio','Supplement',9,3.8)
write(m,'S11_module_pair.csv'); write(mt,'S12_matched_pair.csv'); write(ov,'D_overlap_all_thresholds.csv'); write(cor,'S08_profile_correlation.csv'); write(metrics,'S04_global_metrics_seed.csv'); capture.output(sessionInfo(),file=file.path(out,'Tables','sessionInfo.txt')); message('Finished: ',out)
