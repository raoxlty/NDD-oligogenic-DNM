#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
BASE <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), '05_multihit_architecture/03_new_gene_pair/07_mutability_permutation')
TEST <- identical(Sys.getenv('TEST_MODE','0'),'1')
OUT <- file.path(BASE,if(TEST) '05_module_analysis/03_module_pair_permutation_energy_v1_TEST100' else '05_module_analysis/03_module_pair_permutation_energy_v1')
INT <- file.path(BASE,'05_module_analysis/02_integrated_M01_M07_energy_v1')
G <- c('ASD','DD','Sib');mods <- sprintf('M%02d',1:7)
pairs <- CJ(module1=mods,module2=mods)[module1<=module2];pairs[,pair:=paste(module1,module2,sep='__')]
B <- if(TEST) 100L else 100000L
obs <- fread(file.path(INT,'08_observed_module_pair_counts.tsv'))
stopifnot(all(c('group','module1','module2','n_patients','n_total_patients') %in% names(obs)))
obs[,pair:=paste(module1,module2,sep='__')]
ref <- merge(CJ(group=G,pair=pairs$pair),obs[,.(group,pair,n_patients,n_total_patients)],by=c('group','pair'),all.x=TRUE)
if(anyNA(ref$n_patients) || anyNA(ref$n_total_patients)) stop('Observed counts missing')
R <- list();allresults <- list()
for(g in G){
  files <- if(TEST) file.path(OUT,'parts',sprintf('%s_00001_01000.rds',g)) else
    file.path(OUT,'parts',sprintf('%s_%05d_%05d.rds',g,seq(1L,100000L,by=1000L),seq(1000L,100000L,by=1000L)))
  if(any(!file.exists(files))) stop(g,' missing ',sum(!file.exists(files)),' parts; e.g. ',paste(head(files[!file.exists(files)],3L),collapse=', '))
  ans <- matrix(NA_integer_,nrow=B,ncol=28L,dimnames=list(NULL,pairs$pair))
  ndup <- 0
  for(f in files){
    z <- readRDS(f)
    stopifnot(identical(z$group,g),identical(as.character(z$pairs$pair),as.character(pairs$pair)),
              length(z$ids)==nrow(z$counts),ncol(z$counts)==28L,
              all(z$ids>=1L & z$ids<=B),!anyNA(z$counts))
    if(any(!is.na(ans[z$ids,1L]))) stop('Duplicate ids in ',f)
    ans[z$ids,] <- z$counts
    ndup <- ndup+z$n_collapsed
  }
  if(anyNA(ans)) stop('Incomplete result matrix: ',g)
  if(!TEST) {
    saveRDS(list(group=g,pairs=pairs,counts=ans,n_permutations=B,collapsed_duplicate_gene_rows=ndup),
            file.path(OUT,paste0('01_',g,'_module_pair_permutation_counts.rds')),compress='xz')
  }
  rr <- ref[group==g][match(pairs$pair,ref[group==g,pair])]
  if(anyNA(rr$n_patients)) stop('Missing observed row: ',g)
  o <- rr$n_patients;n <- unique(rr$n_total_patients)
  if(length(n)!=1L) stop('Inconsistent patient denominator: ',g)
  stat <- rbindlist(lapply(seq_len(nrow(pairs)),function(k){
    v <- ans[,k];mu <- mean(v);ss <- sd(v)
    pu <- (1+sum(v>=o[k]))/(B+1);pl <- (1+sum(v<=o[k]))/(B+1)
    data.table(group=g,module1=pairs$module1[k],module2=pairs$module2[k],
      observed=o[k],n_patients=n,expected=mu,sd_perm=ss,
      oe=if(mu>0)o[k]/mu else NA_real_,z=if(ss>0)(o[k]-mu)/ss else NA_real_,
      q025=unname(quantile(v,0.025)),q975=unname(quantile(v,0.975)),
      p_enrichment=pu,p_depletion=pl,p_two_sided=min(1,2*min(pu,pl)))
  }))
  stat[,`:=`(FDR_enrichment=p.adjust(p_enrichment,'BH'),FDR_two_sided=p.adjust(p_two_sided,'BH'))]
  fwrite(stat,file.path(OUT,paste0('03_',g,'_module_pair_inference.tsv')),sep='\t')
  allresults[[g]] <- stat;R[[g]] <- ans
  cat(g,'complete:',B,'permutations; collapsed duplicate gene rows:',ndup,'\n')
}
full <- rbindlist(allresults)
fwrite(full,file.path(OUT,'04_all_groups_module_pair_inference.tsv'),sep='\t')
contrasts <- rbindlist(lapply(c('ASD','DD'),function(g){
  ng <- unique(ref[group==g,n_total_patients]);ns <- unique(ref[group=='Sib',n_total_patients])
  rbindlist(lapply(seq_len(nrow(pairs)),function(k){
    dg <- R[[g]][,k]/ng-R[['Sib']][,k]/ns
    og <- ref[group==g & pair==pairs$pair[k],n_patients]/ng
    os <- ref[group=='Sib' & pair==pairs$pair[k],n_patients]/ns
    delta <- og-os;mu <- mean(dg);s <- sd(dg)
    data.table(contrast=paste0(g,'_vs_Sib'),module1=pairs$module1[k],module2=pairs$module2[k],
      observed_difference=delta,expected_difference=mu,excess_difference=delta-mu,
      sd_perm=s,z=if(s>0)(delta-mu)/s else NA_real_,
      p_excess=(1+sum(dg>=delta))/(B+1),
      p_two_sided=(1+sum(abs(dg-mu)>=abs(delta-mu)))/(B+1))
  }))
}))
contrasts[,`:=`(FDR_excess=p.adjust(p_excess,'BH'),FDR_two_sided=p.adjust(p_two_sided,'BH')),by=contrast]
fwrite(contrasts,file.path(OUT,'05_ASD_DD_vs_Sib_module_pair_contrasts.tsv'),sep='\t')
cat('\nDONE:',OUT,'; 84 group-module statistics, 56 contrasts\n')
print(full[order(group,p_enrichment),head(.SD,5),by=group])
