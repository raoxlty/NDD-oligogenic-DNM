#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
BASE <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), '05_multihit_architecture/03_new_gene_pair/07_mutability_permutation')
INPUT <- file.path(BASE,'02_permutation')
INT <- file.path(BASE,'05_module_analysis/02_integrated_M01_M07_energy_v1')
TEST <- identical(Sys.getenv('TEST_MODE','0'),'1')
OUT <- file.path(BASE,if(TEST) '05_module_analysis/03_module_pair_permutation_energy_v1_TEST100' else '05_module_analysis/03_module_pair_permutation_energy_v1')
PART <- file.path(OUT,'parts');dir.create(PART,recursive=TRUE,showWarnings=FALSE)
setDTthreads(2L)
args <- commandArgs(trailingOnly=TRUE)
task <- if(length(args)) as.integer(args[1]) else as.integer(Sys.getenv('SLURM_ARRAY_TASK_ID','NA'))
if(is.na(task) || task<1L || task>if(TEST) 3L else 300L) stop('Invalid task index')
G <- c('ASD','DD','Sib'); g <- if(TEST) G[task] else G[(task-1L)%/%100L+1L]
fi <- if(TEST) 1L else (task-1L)%%100L+1L
start <- (fi-1L)*1000L+1L;finish <- fi*1000L
f <- file.path(INPUT,g,sprintf('perm_%05d_%05d.rds',start,finish))
if(!file.exists(f)) stop('Missing input: ',f)
output <- file.path(PART,sprintf('%s_%05d_%05d.rds',g,start,finish))
if(file.exists(output)) {
  z <- tryCatch(readRDS(output),error=function(e)NULL)
  needed <- if(TEST) 100L else 1000L
  if(is.list(z) && identical(z$group,g) && length(z$ids)==needed &&
     identical(dim(z$counts),c(needed,28L)) && !anyNA(z$counts)) {
    cat('Existing validated output: ',output,'\n');quit(save='no',status=0L)
  }
  stop('An existing output is invalid. Investigate before overwriting: ',output)
}
mods <- sprintf('M%02d',1:7)
pairs <- CJ(module1=mods,module2=mods)[module1<=module2]
pairs[,pair:=paste(module1,module2,sep='__')]
master <- fread(file.path(INT,'01_M01_M07_background_master.tsv'),select=c('gene',mods))
stopifnot(nrow(master)==19476L,!anyDuplicated(master$gene),nrow(pairs)==28L)
mat <- as.matrix(master[,..mods]);storage.mode(mat)<-'integer'
mask <- as.integer(mat %*% (2L^(0:6)))
mask_lookup <- setNames(mask,master$gene)
bitmat <- outer(0:127,0:6,function(m,k)as.integer(bitwAnd(m,bitwShiftL(1L,k))!=0L))
colnames(bitmat) <- mods
cross <- pairs[module1!=module2]
both <- vapply(seq_len(nrow(cross)),function(k)
  bitmat[,cross$module1[k]]*bitmat[,cross$module2[k]],integer(128))
lookup <- cbind(bitmat,both)
colnames(lookup) <- c(mods,cross$pair)

x <- readRDS(f);setDT(x)
stopifnot(all(c('group','person_key','gene','perm') %in% names(x)))
if(anyNA(x[,.(group,person_key,gene,perm)]) || any(x$group!=g)) stop('Invalid cohort / missing data')
ids <- if(TEST) start:(start+99L) else start:finish
if(TEST) x <- x[perm %in% ids]
if(!identical(sort(unique(x$perm)),ids)) stop('Permutation IDs missing / unexpected')
hits <- switch(g,ASD=2333L,DD=6382L,Sib=528L)
if(any(x[,.(n=.N),by=perm]$n!=hits)) stop('Per-replicate hit count changed')
expected_patients <- switch(g,ASD=1084L,DD=2965L,Sib=251L)
if(any(x[,.(n=uniqueN(person_key)),by=perm]$n!=expected_patients)) stop('Patient count changed')
raw_n <- nrow(x)
x <- unique(x[,.(perm,person_key,gene)],by=c('perm','person_key','gene'))
duplicated_genes <- raw_n-nrow(x)
x[,mask:=unname(mask_lookup[gene])]
if(anyNA(x$mask)) stop('Permutation gene missing from 19,476 background')
for(k in seq_len(ncol(lookup))) set(x,j=colnames(lookup)[k],value=lookup[x$mask+1L,k])
d <- x[,lapply(.SD,sum),by=.(perm,person_key),.SDcols=colnames(lookup)]
rm(x);gc(verbose=FALSE)
if(any(d[,.(n=.N),by=perm]$n!=expected_patients)) stop('Patient count after aggregation changed')
ans <- matrix(0L,nrow=length(ids),ncol=nrow(pairs),dimnames=list(NULL,pairs$pair))
for(k in seq_len(nrow(pairs))){
  a <- pairs$module1[k];b <- pairs$module2[k]
  yes <- if(a==b) d[[a]]>=2L else d[[a]]*d[[b]]>d[[pairs$pair[k]]]
  tt <- tabulate(match(d$perm[yes],ids),nbins=length(ids))
  ans[,k] <- as.integer(tt)
}
if(any(ans>expected_patients)) stop('Invalid pair count > patient count')
result <- list(group=g,ids=ids,pairs=pairs,counts=ans,n_collapsed=duplicated_genes,
               n_hits_per_perm=hits,n_patients_per_perm=expected_patients,source=basename(f))
tmp <- paste0(output,'.',Sys.getpid(),'.tmp')
saveRDS(result,tmp,compress=TRUE)
if(!file.rename(tmp,output)) stop('Cannot commit: ',output)
cat(sprintf('OK %s %d-%d; %d permutations; duplicate-gene hits %d\n',g,min(ids),max(ids),length(ids),duplicated_genes))
