#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(scales)})

# ===== Settings =====
BASE <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), '05_multihit_architecture/03_new_gene_pair/07_mutability_permutation')
NDIR <- file.path(BASE,'04_pair_metrics/STRING_network_distance/score400')
GDIR <- file.path(BASE,'04_pair_metrics/GO_BP_cosine')
MDIR <- file.path(BASE,'05_module_analysis/03_module_pair_permutation_energy_v1')
OUT <- file.path(BASE,'06_paper_pair_plots_energy_v1')
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
for(sub in c('main','supplement','tables')) dir.create(file.path(OUT,sub),recursive=TRUE,showWarnings=FALSE)

GROUPS <- c('ASD','DD','Sib'); MOD <- sprintf('M%02d',1:7)
FILL <- c(ASD='#F7D9D5',DD='#DAEEF4',Sib='#DCDCDC')
EDGE <- c(ASD='#F1877A',DD='#8AD1E4',Sib='#DCDCDC')
DARK <- c(ASD='#A84B37',DD='#377EA0',Sib='#505050')
OBS_RED <- '#D54B48'; EXP_GREY <- '#525A61'
KDE_ADJUST <- 1.8  # 1.4--2.2: larger = smoother; smoothing is visualization only
N_BINS <- 80
N_PERM <- 100000L

TH <- theme_classic(base_size=12)+theme(plot.title=element_text(face='bold',size=13),plot.subtitle=element_text(size=9.5),axis.title=element_text(size=11),plot.margin=margin(10,14,10,10))
require_cols <- function(x,nms,label){z<-setdiff(nms,names(x));if(length(z))stop(label,': missing ',paste(z,collapse=', '))}
plot_save <- function(p,name,folder='main',w=5.3,h=4.1){
  dest <- file.path(OUT,folder,name)
  ggsave(paste0(dest,'.pdf'),plot=p,width=w,height=h,units='in',device="pdf")
  ggsave(paste0(dest,'.png'),plot=p,width=w,height=h,units='in',dpi=350,bg='white')
  cat('Saved ',folder,'/',name,'\n',sep='')
}
row_one <- function(tab,g,metric=NULL){
  ix <- which(as.character(tab[['group']])==g)
  if(!is.null(metric)) ix <- ix[as.character(tab[['metric']][ix])==metric]
  if(length(ix)!=1L) stop('Expected 1 row for ',g,' ',metric,'; found ',length(ix))
  tab[ix]
}
read_perm <- function(dir0,g,prefix,metric){
  paths <- sort(list.files(file.path(dir0,g),pattern=paste0('^',prefix,'_[0-9]+_[0-9]+\\.tsv$'),full.names=TRUE))
  if(length(paths)!=100L)stop(prefix,' ',g,': expected 100 permutation files; found ',length(paths))
  dt <- rbindlist(lapply(paths,function(f)fread(f,select=c('perm',metric))),use.names=TRUE)
  require_cols(dt,c('perm',metric),'permutation')
  if(nrow(dt)!=N_PERM || anyDuplicated(dt[['perm']]) || !identical(sort(as.integer(dt[['perm']])),seq_len(N_PERM)))stop('Incomplete permutation IDs: ',prefix,' ',g)
  x<-as.numeric(dt[[metric]]);if(any(!is.finite(x)))stop('Non-finite values: ',prefix,' ',g,' ',metric)
  x
}
fmtp <- function(p){if(!is.finite(p))return('FDR unavailable');if(p<0.001)return('FDR < 0.001');sprintf('FDR = %.3f',p)}

# ===== Density: null distribution, observed red line, expected dashed line =====
plot_dist <- function(g,metric,dir0,prefix,observed,stats,xlabel,out_name,folder='main',adjust=KDE_ADJUST){
  require_cols(observed,c('group',metric),'observed');require_cols(stats,c('group','metric','expected','FDR_BH'),'statistics')
  o <- row_one(observed,g);r <- row_one(stats,g,metric)
  ov <- as.numeric(o[[metric]][1]);ev <- as.numeric(r[['expected']][1]);fdr <- as.numeric(r[['FDR_BH']][1])
  v <- read_perm(dir0,g,prefix,metric)
  if(!is.finite(ov) || !is.finite(ev))stop('Bad observed/expected: ',prefix,' ',g,' ',metric)
  if(abs(mean(v)-ev)>max(1e-7,abs(ev)*1e-5))stop('Expected mean mismatch: ',prefix,' ',g,' ',metric)
  kd <- density(v,adjust=adjust,n=2048,na.rm=TRUE)
  dd <- data.frame(x=kd$x,y=kd$y)
  raw <- data.frame(x=v)
  # x range includes observed even if outside null distribution; use expand rather than clipping
  xr <- range(c(kd$x,ov,ev)); pad <- max(diff(xr)*0.035,.Machine$double.eps)
  p <- ggplot()+
    geom_histogram(data=raw,aes(x=x,y=after_stat(density)),bins=N_BINS,fill=FILL[[g]],colour='white',linewidth=0.1,alpha=.72)+
    geom_area(data=dd,aes(x=x,y=y),fill=FILL[[g]],alpha=.45)+
    geom_line(data=dd,aes(x=x,y=y),colour=EDGE[[g]],linewidth=0.6)+
    geom_vline(xintercept=ev,linetype='dashed',linewidth=.78,colour=EXP_GREY)+
    geom_vline(xintercept=ov,linewidth=1,colour=OBS_RED)+
    coord_cartesian(xlim=c(xr[1]-pad,xr[2]+pad))+
    labs(title=paste(g,'|',if(prefix=='DIST')'STRING network proximity' else 'GO BP'),
         subtitle=sprintf('Observed = %.5g  |  Expected = %.5g  |  %s',ov,ev,fmtp(fdr)),x=xlabel,y='Permutation density')+TH
  plot_save(p,out_name,folder,w=5.8,h=4.3)
  invisible(data.table(group=g,metric=metric,observed=ov,expected=ev,FDR_BH=fdr,n_perm=length(v)))
}

# ===== Network reachability: observed vs expected, 95% permutation interval =====
plot_reachability <- function(g,ns,folder='supplement'){
  r <- row_one(ns,g,'patient_reachable_fraction')
  v <- 100*read_perm(NDIR,g,'DIST','patient_reachable_fraction')
  ob <- 100*as.numeric(r[['observed']][1]); ex <- 100*as.numeric(r[['expected']][1])
  ci <- as.numeric(quantile(v,c(.025,.975),names=FALSE))
  tab <- data.frame(type=factor(c('Observed','Expected'),levels=c('Observed','Expected')),value=c(ob,ex))
  p <- ggplot(tab,aes(type,value))+
    geom_col(aes(fill=type),width=.58,colour=DARK[[g]],linewidth=.5)+
    geom_errorbar(data=data.frame(type=factor('Expected',levels=levels(tab$type)),ymin=ci[1],ymax=ci[2]),
                  aes(x=type,ymin=ymin,ymax=ymax),inherit.aes=FALSE,width=.16,linewidth=.7,colour=EXP_GREY)+
    geom_text(aes(label=sprintf('%.3f%%',value)),vjust=-.8,size=3.8)+
    scale_fill_manual(values=c(Observed=FILL[[g]],Expected='white'))+
    scale_y_continuous(limits=c(0,105),breaks=c(0,25,50,75,100),expand=expansion(mult=c(0,.02)))+
    labs(title=paste(g,'| STRING network reachability'),
         subtitle=paste('Patient-weighted; expected 95% permutation interval;',fmtp(as.numeric(r[['FDR_BH']][1]))),
         x=NULL,y='Reachable within-patient gene pairs (%)')+
    TH+theme(legend.position='none')
  plot_save(p,paste0(g,'_STRING_distance_reachability_bars'),folder,w=5.0,h=4.2)
}

# ===== Module pairs: fill = O/E; two lines = observed % and O/E x significance =====
plot_module <- function(mi,g,shared_max,folder='main'){
  z <- copy(mi[which(as.character(mi[['group']]) == g)])
  if(nrow(z) != 28L || anyNA(z$oe) || !all(z$module1 <= z$module2)) stop('Invalid module pairs: ', g)

  z[, obs_pct := 100 * observed / n_patients]

  # FDR星号分级
  z[, sig := fifelse(FDR_enrichment < 0.001, '***',
              fifelse(FDR_enrichment < 0.01,  '**',
              fifelse(FDR_enrichment < 0.05,  '*', '')))]

  # 格内标签：只显示比例 + 星号
  z[, label := ifelse(sig == '', sprintf('%.1f%%', obs_pct),
                    sprintf('%.1f%%\n%s', obs_pct, sig))]

  # O/E作为填色
  z[, fillval := pmax(1, pmin(oe, shared_max))]

  z[, `:=`(
    module1 = factor(module1, levels = rev(MOD)),
    module2 = factor(module2, levels = MOD)
  )]

  p <- ggplot(z, aes(module2, module1, fill = fillval)) +
    geom_tile(colour = 'white', linewidth = 0.65) +
    geom_text(aes(label = label), size = 3.2, colour = '#222222') +
    coord_fixed() +
    scale_fill_gradient(
      low = 'white',
      high = EDGE[[g]],
      limits = c(1, shared_max),
      breaks = pretty(c(1, shared_max), n = 5),
      oob = scales::squish) +
    labs(
      title = paste(g, '| Functional module pairs'),
      subtitle = 'Cell: observed individuals (%); fill: O/E; * FDR < 0.05, ** FDR < 0.01, *** FDR < 0.001',
      x = NULL, y = NULL, fill = 'O/E') +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(face = 'bold', size = 13),
      plot.subtitle = element_text(size = 9.5),
      axis.text = element_text(colour = '#333333'),
      legend.position = 'right')

  plot_save(p, paste0(g, '_ModulePairs_pctStar'), folder, w = 7.4, h = 6.3)
}

# ===== Supplement: observed case-vs-sibling module-pair proportions =====
plot_observed_control <- function(mi,g){
  a<-copy(mi[which(mi[['group']]==g),.(module1,module2,observed,n_patients)])
  b<-copy(mi[which(mi[['group']]=='Sib'),.(module1,module2,observed,n_patients)])
  a[,`:=`(group=g,pct=100*observed/n_patients)];b[,`:=`(group='Sib',pct=100*observed/n_patients)]
  d<-rbindlist(list(a,b));d[,pair:=paste(module1,module2,sep='–')]
  order_pairs<-paste(mi[which(mi[['group']]==g),module1],mi[which(mi[['group']]==g),module2],sep='–')
  d[,pair:=factor(pair,levels=order_pairs)]
  p<-ggplot(d,aes(pair,pct,fill=group))+
    geom_col(position=position_dodge(width=.75),width=.69)+
    scale_fill_manual(values=FILL)+labs(title=paste(g,'vs Sib | Observed module-pair proportion'),subtitle='Descriptive comparison of multi-hit individuals; not a statistical case-control test',x=NULL,y='Individuals with combination (%)',fill=NULL)+
    TH+theme(axis.text.x=element_text(angle=65,hjust=1,size=7),legend.position='top')
  plot_save(p,paste0(g,'_vs_Sib_observed_module_pairs'),'supplement',w=11,h=4.6)
}

# ===== Input tables and validation =====
no<-fread(file.path(NDIR,'02_observed_network_distance.tsv'))
ns<-fread(file.path(NDIR,'03_network_distance_empirical_statistics.tsv'))
go<-fread(file.path(GDIR,'01_observed_GO_BP_cosine.tsv'))
gs<-fread(file.path(GDIR,'02_GO_BP_cosine_statistics.tsv'))
mi<-fread(file.path(MDIR,'04_all_groups_module_pair_inference.tsv'))
require_cols(mi,c('group','module1','module2','observed','n_patients','expected','oe','FDR_enrichment'),'modules')
if(nrow(mi)!=84L)stop('Expected 84 module-pair summary rows, got ',nrow(mi))
require_cols(ns,c('group','metric','observed','expected','FDR_BH'),'STRING network distance')
if(nrow(ns)!=12L)stop('Expected 12 network distance summary rows, got ',nrow(ns))
shared_max<-max(5,ceiling(max(mi[['oe']][mi[['group']] %in% c('ASD','DD')],na.rm=TRUE)*2)/2)

# Main: STRING shortest-path proximity (score >= 400 network) and GO BP cosine
checks<-list()
for(g in GROUPS){
  subdir<-if(g=='Sib')'supplement' else 'main'
  checks[[paste0(g,'_STRING_distance')]]<-plot_dist(g,'patient_inverse_distance',NDIR,'DIST',no,ns,
    'Mean inverse shortest-path distance (STRING score >= 400)',paste0(g,'_STRING_distance_patient_inverse_density'),subdir,adjust=1.65)
  checks[[paste0(g,'_GO')]]<-plot_dist(g,'patient_mean_GO',GDIR,'GO',go,gs,
    'GO BP ancestor-expanded IDF-weighted cosine similarity',paste0(g,'_GO_patient_mean_density'),subdir,adjust=1.85)
  plot_reachability(g,ns,'supplement')
  plot_module(mi,g,shared_max,subdir)
}
for(g in c('ASD','DD'))plot_observed_control(mi,g)

# Pair-weighted analyses as optional supplementary distributions
for(g in GROUPS){
  plot_dist(g,'pair_inverse_distance',NDIR,'DIST',no,ns,'Pair-weighted inverse shortest-path distance (STRING score >= 400)',paste0(g,'_STRING_distance_pair_inverse_density'),'supplement',adjust=1.65)
  plot_dist(g,'pair_mean_GO',GDIR,'GO',go,gs,'Pair-weighted GO BP cosine similarity',paste0(g,'_GO_pair_weighted_density'),'supplement',adjust=1.85)
}

# Supplementary tables: unchanged source statistics + a convenient proportion summary
fwrite(ns,file.path(OUT,'tables','STRING_network_distance_empirical_statistics.tsv'),sep='\t')
fwrite(gs,file.path(OUT,'tables','GO_BP_cosine_statistics.tsv'),sep='\t')
fwrite(mi,file.path(OUT,'tables','Module_pair_inference.tsv'),sep='\t')
modtab<-copy(mi);modtab[,`:=`(observed_percent=100*observed/n_patients,expected_percent=100*expected/n_patients)]
fwrite(modtab,file.path(OUT,'tables','Module_pair_observed_expected_percent.tsv'),sep='\t')
fwrite(rbindlist(checks),file.path(OUT,'tables','Figure_metric_QC.tsv'),sep='\t')
cat('DONE. All plots at: ',OUT,'\n',sep='')
