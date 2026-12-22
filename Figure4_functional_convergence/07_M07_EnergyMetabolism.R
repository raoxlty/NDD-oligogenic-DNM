#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(AnnotationDbi);library(org.Hs.eg.db)})
BASE <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), '05_multihit_architecture/03_new_gene_pair/07_mutability_permutation')
OUT <- file.path(BASE,'05_module_analysis/01_reference/M07_EnergyMetabolism')
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
setDTthreads(2L)
# GO:0006091 includes energy precursor generation and energy liberation.
# GOALL includes annotations propagated through descendants: no manual GO term selection.
GO_ID <- 'GO:0006091'
map <- fread(file.path(BASE,'03_pair_reference/STRING/01_STRING_gene_mapping.tsv'))[,.(gene_id,gene)]
stopifnot(nrow(map)==19476L,!anyDuplicated(map$gene_id),!anyDuplicated(map$gene))
anno <- as.data.table(AnnotationDbi::select(org.Hs.eg.db,keys=GO_ID,keytype='GOALL',columns=c('ENTREZID','SYMBOL')))
anno <- unique(anno[!is.na(SYMBOL)&nzchar(SYMBOL),.(gene=as.character(SYMBOL),ENTREZID=as.character(ENTREZID))])
if(nrow(anno)<100L)stop('Unexpectedly small GO annotation set; verify GOALL annotations.')
# Only exact matching approved human SYMBOL identifiers in fixed background.
master <- copy(map)
master[,M07:=as.integer(gene %in% anno$gene)]
if(anyNA(master$M07)||sum(master$M07)<100L)stop('M07 mapping unexpectedly small or invalid')
setorder(master,gene_id)
fwrite(master,file.path(OUT,'01_M07_background_master.tsv'),sep='\t')
fwrite(anno,file.path(OUT,'02_GO0006091_source_symbols.tsv'),sep='\t')
selected <- merge(master[M07==1L],unique(anno[,.(gene)]),by='gene',all.x=TRUE,sort=FALSE)
fwrite(selected,file.path(OUT,'03_selected_M07_genes.tsv'),sep='\t')
cat(sprintf('M07 energy metabolism GO:%s: %d genes from %d GO symbols matched in fixed %d-gene background\n',GO_ID,sum(master$M07),uniqueN(anno$gene),nrow(master)))
cat('GO annotation package version: ',as.character(packageVersion('org.Hs.eg.db')),'\n',sep='')
