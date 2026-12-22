#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(igraph)})
BASE <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), '05_multihit_architecture/03_new_gene_pair/07_mutability_permutation')
REF <- file.path(BASE,'03_pair_reference/STRING'); PERM <- file.path(BASE,'02_permutation')
OUT <- file.path(BASE,'04_pair_metrics/STRING_network_distance')
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
MODE <- Sys.getenv('MODE','prepare'); TASK <- as.integer(Sys.getenv('SLURM_ARRAY_TASK_ID','1'))
THRESH <- as.integer(Sys.getenv('STRING_THRESHOLD','400')); CHUNK <- 1000L
N_PERM <- 100000L; BATCH <- as.integer(Sys.getenv('DIST_BATCH','100'))
G <- c('ASD','DD','Sib'); setDTthreads(as.integer(Sys.getenv('SLURM_CPUS_PER_TASK','2')))
if(!THRESH %in% c(400L,700L))stop('Threshold must be 400 or 700')
if(BATCH<1L)stop('DIST_BATCH must be positive')
DIR <- file.path(OUT,paste0('score',THRESH));dir.create(DIR,recursive=TRUE,showWarnings=FALSE)
MAP <- file.path(REF,'01_STRING_gene_mapping.tsv')
REFEDGE <- file.path(REF,'02_STRING_gene_pairs.rds')
DIST <- file.path(DIR,'01_shortest_path_raw_matrix.rds')
OBSFILE <- file.path(DIR,'02_observed_network_distance.tsv')
METRICS <- c('patient_inverse_distance','pair_inverse_distance','patient_reachable_fraction','pair_reachable_fraction')

# Raw byte matrix: 0=self; 1..254=shortest path steps; 255=unreachable or unmapped.
# 0 for the same gene is explicitly excluded at the pair-statistics stage.
if(MODE=='prepare'){
  if(file.exists(DIST))stop('Reference exists: ',DIST,'; remove manually only if deliberately rebuilding')
  map <- fread(MAP);setorder(map,gene_id)
  stopifnot(identical(map$gene_id,seq_len(nrow(map))),!anyDuplicated(map$gene))
  n <- nrow(map);mapped <- as.logical(map$mapped)
  ref <- as.data.table(readRDS(REFEDGE))
  stopifnot(all(c('g1','g2','score') %in% names(ref)))
  ed <- ref[score>=THRESH & g1!=g2 & mapped[g1] & mapped[g2],.(g1,g2)]
  ed <- unique(ed); rm(ref); gc(FALSE)
  graph <- igraph::make_empty_graph(n=n,directed=FALSE)
  if(nrow(ed))graph <- igraph::add_edges(graph,as.vector(t(as.matrix(ed))))
  cat(sprintf('Network: score >= %d; genes=%d; edges=%d; mapped=%d\n',THRESH,n,igraph::ecount(graph),sum(mapped)))
  out <- matrix(as.raw(255L),nrow=n,ncol=n)
  active <- which(mapped & igraph::degree(graph)>0L)
  # Igaph distances() returns Inf for disconnected gene pairs.
  # Compute bounded batches and store as 1-byte shortest path lengths.
  for(i in seq.int(1L,length(active),by=128L)){
    ix <- active[seq.int(i,min(i+127L,length(active)))]
    d <- igraph::distances(graph,v=ix,to=seq_len(n),weights=NA,mode='all')
    if(any(d[is.finite(d)]>254))stop('Shortest path >254; raw encoding unsupported')
    d[!is.finite(d)] <- 255
    out[ix,] <- as.raw(as.vector(matrix(as.integer(d),nrow=length(ix),byrow=FALSE)))
    if((i-1L)%%2048L==0L)cat('Computed sources:',i,'/',length(active),'\n')
  }
  # Ensure all mapped genes have valid self distances, even isolates.
  diag(out) <- replace(diag(out),mapped,as.raw(0L))
  stopifnot(all(diag(out)[mapped]==as.raw(0L)))
  saveRDS(list(matrix=out,genes=map$gene,mapped=mapped,threshold=THRESH,
               n_edges=igraph::ecount(graph),n_nodes=n),DIST,compress='gzip')
  cat('Saved reference: ',DIST,'\n');quit(save='no')
}

if(!file.exists(DIST))stop('Missing reference; first run MODE=prepare: ',DIST)
r <- readRDS(DIST); D <- r$matrix; genes <- r$genes; mapped <- as.logical(r$mapped)
stopifnot(r$threshold==THRESH,is.raw(D),nrow(D)==length(genes),ncol(D)==length(genes))
gene_id <- setNames(seq_along(genes),genes)
pat <- fread(file.path(PERM,'04_multihit_patients.tsv'));setorder(pat,group,person_key)
make_index <- function(p){
  start <- cumsum(c(1L,head(p$n_hit,-1L)))
  rbindlist(lapply(seq_len(nrow(p)),function(i){a<-combn(seq.int(start[i],length.out=p$n_hit[i]),2L);data.table(pid=i,i1=a[1,],i2=a[2,])}))
}
calc <- function(x,p,idx){
  setorder(x,perm,person_key); ids <- sort(unique(x$perm)); slots <- rep(p$person_key,p$n_hit)
  stopifnot(nrow(x)==length(slots)*length(ids),identical(as.character(x$person_key),rep(as.character(slots),length(ids))),identical(x$perm,rep(ids,each=length(slots))))
  gid <- unname(gene_id[x$gene]);if(anyNA(gid))stop('Gene not in reference')
  gm <- matrix(gid,nrow=length(slots),ncol=length(ids))
  a <- as.vector(gm[idx$i1,,drop=FALSE]);b <- as.vector(gm[idx$i2,,drop=FALSE])
  evaluable <- mapped[a] & mapped[b] & a!=b
  step <- as.integer(D[cbind(a,b)]); reachable <- evaluable & step>=1L & step<255L
  # Inverse shortest distance: 1 for direct, 1/2 for two hops, 0 if disconnected.
  # Unmapped / self pairs are NA, never equated with disconnected pairs.
  closeness <- rep(NA_real_,length(a));closeness[evaluable] <- 0
  closeness[reachable] <- 1/step[reachable]
  link <- rep(NA_real_,length(a));link[evaluable] <- as.numeric(reachable[evaluable])
  z <- data.table(perm=rep(ids,each=nrow(idx)),pid=rep(idx$pid,length(ids)),closeness=closeness,link=link,step=step,evaluable=evaluable,reachable=reachable)
  pm <- z[,.(inv=if(all(is.na(closeness))) NA_real_ else mean(closeness,na.rm=TRUE),
              reach=if(all(is.na(link))) NA_real_ else mean(link,na.rm=TRUE),n_eval=sum(evaluable)),by=.(perm,pid)]
  pw <- pm[,.(patient_inverse_distance=mean(inv,na.rm=TRUE),patient_reachable_fraction=mean(reach,na.rm=TRUE),
                n_valid_patients=sum(n_eval>0)),by=perm]
  qw <- z[,.(n_pairs=.N,n_valid_pairs=sum(evaluable),n_reachable_pairs=sum(reachable),
             pair_inverse_distance=mean(closeness,na.rm=TRUE),pair_reachable_fraction=mean(link,na.rm=TRUE),
             pair_mean_finite_steps=if(any(reachable))mean(step[reachable]) else NA_real_),by=perm]
  ans <- merge(pw,qw,by='perm')
  ans[,`:=`(n_patients=nrow(p),patient_coverage=n_valid_patients/nrow(p),pair_coverage=n_valid_pairs/n_pairs)]
  for(nm in names(ans))if(is.numeric(ans[[nm]]))set(ans,which(is.nan(ans[[nm]])),nm,NA_real_)
  ans
}
if(MODE=='observed'){
  obs <- fread(file.path(PERM,'04_observed_multihit_edges.tsv'))
  z <- rbindlist(lapply(G,function(g){p<-pat[pat[['group']]==g];x<-obs[obs[['group']]==g,.(person_key,gene)];x[,perm:=0L];o<-calc(x,p,make_index(p));o[,group:=g];cat('Observed',g,'reachable pairs:',o$n_reachable_pairs,'/',o$n_valid_pairs,'\n');o}),fill=TRUE)
  setcolorder(z,c('group',setdiff(names(z),'group')));fwrite(z,OBSFILE,sep='\t');quit(save='no')
}
if(MODE=='permute'){
  if(TASK<1L || TASK>300L)stop('SLURM_ARRAY_TASK_ID must be 1..300')
  gi <- (TASK-1L)%/%100L+1L; gr <- G[gi];ci <- (TASK-1L)%%100L+1L
  s <- (ci-1L)*CHUNK+1L;e <- ci*CHUNK
  od <- file.path(DIR,gr);dir.create(od,recursive=TRUE,showWarnings=FALSE)
  outfile <- file.path(od,sprintf('DIST_%05d_%05d.tsv',s,e))
  if(file.exists(outfile)){
    old<-tryCatch(fread(outfile),error=function(e)NULL)
    if(!is.null(old)&&nrow(old)==CHUNK&&all(METRICS%in%names(old))&&identical(old$perm,s:e)&&all(old$group==gr)){
      cat('SKIP validated:',outfile,'\n');quit(save='no')
    }
    stop('Existing output malformed: ',outfile)
  }
  p<-pat[pat[['group']]==gr];idx<-make_index(p)
  x<-as.data.table(readRDS(file.path(PERM,gr,sprintf('perm_%05d_%05d.rds',s,e))))
  stopifnot(identical(sort(unique(x$perm)),s:e),nrow(x)==sum(p$n_hit)*CHUNK)
  ans<-rbindlist(lapply(seq.int(s,e,by=BATCH),function(k){calc(x[perm>=k & perm<=min(k+BATCH-1L,e)],p,idx)}))
  stopifnot(nrow(ans)==CHUNK,identical(ans$perm,s:e))
  ans[,group:=gr];setcolorder(ans,c('group',setdiff(names(ans),'group')))
  tmp<-paste0(outfile,'.tmp_',Sys.getpid());fwrite(ans,tmp,sep='\t');if(!file.rename(tmp,outfile))stop('Failed saving: ',outfile)
  cat('DONE',gr,s,e,'\n');quit(save='no')
}
if(MODE=='summary'){
  ob<-fread(OBSFILE);stats<-list();qc<-list()
  for(g in G){
    fs<-sort(list.files(file.path(DIR,g),pattern='^DIST_[0-9]+_[0-9]+\\.tsv$',full.names=TRUE))
    if(length(fs)!=100L)stop(g,' expected 100 chunks, found ',length(fs))
    x<-rbindlist(lapply(fs,fread));setorder(x,perm)
    stopifnot(nrow(x)==N_PERM,identical(x$perm,seq_len(N_PERM)),all(x$group==g))
    o<-ob[ob[['group']]==g];stopifnot(nrow(o)==1L)
    for(m in METRICS){
      v<-x[[m]];observed<-o[[m]]
      if(length(observed)!=1L || !is.finite(observed) || any(!is.finite(v)))stop('Invalid metric ',g,' ',m)
      mu<-mean(v);sdv<-sd(v);p_hi<-(1+sum(v>=observed))/(N_PERM+1);p_lo<-(1+sum(v<=observed))/(N_PERM+1)
      stats[[length(stats)+1L]]<-data.table(group=g,metric=m,n_perm=N_PERM,observed=observed,expected=mu,
        difference=observed-mu,OE=if(mu!=0)observed/mu else NA_real_,Z=if(sdv>0)(observed-mu)/sdv else NA_real_,
        P_greater=p_hi,P_less=p_lo,P_two=min(1,2*min(p_hi,p_lo)))
    }
    qc[[g]]<-data.table(group=g,threshold=THRESH,n_pairs=o$n_pairs,
      observed_pair_coverage=o$pair_coverage,expected_pair_coverage=mean(x$pair_coverage),
      observed_reachable_fraction=o$pair_reachable_fraction,expected_reachable_fraction=mean(x$pair_reachable_fraction),
      observed_mean_finite_steps=o$pair_mean_finite_steps,expected_mean_finite_steps=mean(x$pair_mean_finite_steps,na.rm=TRUE),
      observed_valid_pairs=o$n_valid_pairs,observed_reachable_pairs=o$n_reachable_pairs)
  }
  stat<-rbindlist(stats);stat[,FDR_BH:=p.adjust(P_two,'BH')]
  fwrite(stat,file.path(DIR,'03_network_distance_empirical_statistics.tsv'),sep='\t')
  fwrite(rbindlist(qc),file.path(DIR,'04_network_distance_coverage_QC.tsv'),sep='\t')
  print(stat);quit(save='no')
}
stop('Unknown MODE: ',MODE)
