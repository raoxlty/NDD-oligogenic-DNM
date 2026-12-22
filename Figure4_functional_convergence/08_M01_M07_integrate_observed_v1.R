#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
BASE <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), '05_multihit_architecture/03_new_gene_pair/07_mutability_permutation')
REF <- file.path(BASE,'05_module_analysis/01_reference')
OUT <- file.path(BASE,'05_module_analysis/02_integrated_M01_M07_energy_v1')
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
setDTthreads(4)
mods <- sprintf('M%02d',1:7)
paths <- c(M01='M01_SynGO/08_M01_background_master.tsv',M02='M02_EpiFactors/09_M02_background_master.tsv',M03='M03_HumanTF/10_M03_background_master.tsv',M04='M04_Neurodevelopment/06_M04_background_master.tsv',M05='M05_Cytoskeleton_Trafficking/06_M05_background_master.tsv',M06='M06_ProteostasisNetwork/09_M06_background_master.tsv',M07='M07_EnergyMetabolism/01_M07_background_master.tsv')
cat('\n========== 1. Integrate seven modules ==========', '\n')
map <- fread(file.path(BASE,'03_pair_reference/STRING/01_STRING_gene_mapping.tsv'))[,.(gene_id,gene)]
stopifnot(nrow(map)==19476L,!anyDuplicated(map$gene_id),!anyDuplicated(map$gene))
master <- copy(map)
for(m in mods) {
  f <- file.path(REF,paths[[m]]);if(!file.exists(f)) stop('Missing file: ',f)
  x <- fread(f);stopifnot(all(c('gene_id','gene',m) %in% names(x)),nrow(x)==19476L,!anyDuplicated(x$gene_id))
  setkey(x,gene_id)
  x <- x[master$gene_id]
  if(anyNA(x$gene) || !identical(as.character(x$gene),as.character(master$gene))) stop('Background gene mismatch: ',m)
  z <- as.integer(x[[m]]);if(anyNA(z)||any(!z %in% 0:1)) stop('Nonbinary module flag: ',m)
  master[,(m):=z]
  cat(m,'=',sum(z),'genes\n')
}
setorder(master,gene_id)
master[,n_modules:=rowSums(.SD),.SDcols=mods]
master[,module_labels:=apply(.SD,1,function(z) paste(mods[which(z==1L)],collapse=';')),.SDcols=mods]
fwrite(master,file.path(OUT,'01_M01_M07_background_master.tsv'),sep='\t')
cat('Genes assigned to >=1 modules:',sum(master$n_modules>0),'\n')
cat('\n========== 2. Module overlap QC ==========', '\n')
size <- data.table(module=mods,n_genes=vapply(mods,function(m)sum(master[[m]]),integer(1)))
size[,fraction:=n_genes/nrow(master)]
fwrite(size,file.path(OUT,'02_module_sizes.tsv'),sep='\t')
comb <- CJ(module1=mods,module2=mods)
comb[,`:=`(n_intersection=mapply(function(a,b)sum(master[[a]]==1L & master[[b]]==1L),module1,module2),n_union=mapply(function(a,b)sum(master[[a]]==1L | master[[b]]==1L),module1,module2))]
comb[,jaccard:=n_intersection/n_union]
fwrite(comb,file.path(OUT,'03_module_overlap_matrix_long.tsv'),sep='\t')
fwrite(master[,.(gene_id,gene,n_modules,module_labels)][n_modules>1],file.path(OUT,'04_multimodule_genes.tsv'),sep='\t')
cat('\n========== 3. Map observed multi-hit events ==========', '\n')
obs <- fread(file.path(BASE,'02_permutation/04_observed_multihit_edges.tsv'))
stopifnot(all(c('group','person_key','gene') %in% names(obs)))
if(anyNA(obs[,.(group,person_key,gene)])) stop('Missing group/person/gene in observed data')
if(anyDuplicated(obs[,.(group,person_key,gene)])) cat('WARNING: duplicate patient-gene rows detected; collapsing to distinct genes for gene-pair analyses\n')
obs <- unique(obs[,.(group,person_key,gene)])
obs <- merge(obs,master,by='gene',all.x=TRUE,sort=FALSE)
if(anyNA(obs$gene_id)) stop('Observed genes missing from fixed background')
patient_qc <- obs[,.(n_distinct_genes=uniqueN(gene),n_module_annotated_genes=sum(n_modules>0)),by=.(group,person_key)]
patient_qc[,n_unannotated_genes:=n_distinct_genes-n_module_annotated_genes]
fwrite(patient_qc,file.path(OUT,'05_observed_patient_gene_QC.tsv'),sep='\t')
# Count each patient's membership in each module (>=1 gene; >=2 DISTINCT genes).
patmod <- rbindlist(lapply(mods,function(m) obs[,.(n_genes=sum(get(m)==1L)),by=.(group,person_key)][,module:=m]))
patmod[,`:=`(any_hit=as.integer(n_genes>=1L),two_genes=as.integer(n_genes>=2L))]
fwrite(patmod,file.path(OUT,'06_observed_patient_module_counts.tsv'),sep='\t')
cat('\n========== 4. Patient module-pairs: distinct genes required ==========', '\n')
# A pair Mx-My is present ONLY if TWO DIFFERENT GENES from the same individual
# can be assigned to Mx and My respectively. A single multiply annotated gene
# can NEVER create a module pair by itself. Individuals are counted once per pair.
pair_labels <- unique(CJ(module1=mods,module2=mods)[module1<=module2])
pp <- obs[,{
  z <- as.matrix(.SD)
  found <- matrix(FALSE,7L,7L)
  if(nrow(z)>=2L) for(i in seq_len(nrow(z)-1L)) for(j in (i+1L):nrow(z)) {
    ai <- which(z[i,]==1L);bj <- which(z[j,]==1L)
    if(length(ai) && length(bj)) for(a in ai) for(b in bj) {
      found[min(a,b),max(a,b)] <- TRUE
    }
    aj <- which(z[j,]==1L);bi <- which(z[i,]==1L)
    if(length(aj) && length(bi)) for(a in aj) for(b in bi) {
      found[min(a,b),max(a,b)] <- TRUE
    }
  }
  ij <- which(found,arr.ind=TRUE)
  if(!nrow(ij)) list(module1=character(),module2=character()) else
    list(module1=mods[ij[,1]],module2=mods[ij[,2]])
},by=.(group,person_key),.SDcols=mods]
if(nrow(pp)) {
  if(anyDuplicated(pp[,.(group,person_key,module1,module2)])) stop('Duplicate patient-module pairs')
}
fwrite(pp,file.path(OUT,'07_observed_patient_module_pairs.tsv'),sep='\t')
all_groups <- sort(unique(obs$group))
summary <- CJ(group=all_groups,module1=mods,module2=mods)[module1<=module2]
counts <- pp[,.(n_patients=.N),by=.(group,module1,module2)]
summary[counts,on=.(group,module1,module2),n_patients:=i.n_patients]
summary[is.na(n_patients),n_patients:=0L]
den <- patient_qc[,.(n_total_patients=.N),by=group]
summary <- merge(summary,den,by='group',all.x=TRUE)
summary[,fraction_patients:=n_patients/n_total_patients]
setorder(summary,group,module1,module2)
fwrite(summary,file.path(OUT,'08_observed_module_pair_counts.tsv'),sep='\t')
cat('\nObserved group sizes:\n');print(den)
cat('\nModule sizes:\n');print(size)
cat('\nTop observed distinct-gene module pairs by group:\n')
print(summary[order(group,-n_patients),head(.SD,10),by=group])
cat('\nDONE. Files at:',OUT,'\n')
cat('NEXT: inspect one permutation RDS structure and then evaluate all 28 module pairs against the same 100,000 mutability-weighted permutations.\n')
