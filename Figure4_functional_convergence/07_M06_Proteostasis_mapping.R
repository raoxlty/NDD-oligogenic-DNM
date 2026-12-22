#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(readxl); library(AnnotationDbi); library(org.Hs.eg.db)})
BASE <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/03_new_gene_pair/07_mutability_permutation")
RAW <- file.path(BASE,"05_module_analysis/00_raw_databases/ProteostasisNetwork")
OUT <- file.path(BASE,"05_module_analysis/01_reference/M06_ProteostasisNetwork")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE); setDTthreads(4)
file <- file.path(RAW,"Proteostasis_Network_Annotation_v4.3.4.xlsx")
stopifnot(file.exists(file))
cat("\n========== 1. Read PN v4.3.4 =========\n")
x <- as.data.table(read_excel(file,sheet="DENSE",.name_repair="unique"))
needed <- c("Gene ID","Gene Symbol","UniProt ID","Branch","Class","Group","Type","Subtype")
stopifnot(all(needed %in% names(x)))
setnames(x,c("Gene ID","Gene Symbol","UniProt ID","Branch","Class","Group","Type","Subtype"),c("entrez","source_symbol","uniprot","branch","class","group","type","subtype"))
for(v in c("entrez","source_symbol","uniprot","branch","class","group","type","subtype")) x[,(v):=trimws(as.character(get(v)))]
x[entrez %in% c("","NA","#","(none known)"),entrez:=NA_character_]
x[,entrez:=sub("\\.0$","",entrez)]
x[,record_id:=.I]
cat("DENSE annotations:",nrow(x),"; unique original symbols:",uniqueN(x$source_symbol),"\n")

cat("\n========== 2. Define protein-machinery selection =========\n")
# Class-driven curation on PN v4.3.4. No data-driven selection by ASD/DD hits.
# UPS: do not accept all ubiquitin-binding proteins or all UBL-domain proteins.
ups_main <- c("E1 activating enzymes","E2 conjugating enzymes","E3 ubiquitin and UBL ligases", "DUBs and UBL demodifiers","Proteasome and associated proteins","VCP and associated proteins")
ups_bind_groups <- c("E3 ligase","E3 ligase / UBLM","DUB","E2 conjugating enzyme","Proteasome adaptor","VCP adaptor")
# 'Ubiquitin and UBL proteins' includes 90 UBL-domain proteins, which are not necessarily modifiers.
ups_mod_groups <- c("Ubiquitin","Ubiquitin-like modifier")
alp_classes <- c("Phagophore initiation and expansion","Autophagy substrate selection","Autophagosome closure maturation and lysosome fusion","Autophagic lysosome reformation","Microautophagy","Chaperone-mediated autophagy")
alp_lys_groups <- c("Lysosomal protein catabolism","Regulation of lysosomal environment")
other_fold_branches <- c("Cytonuclear proteostasis","ER proteostasis","Mitochondrial proteostasis","Nuclear proteostasis","Extracellular proteostasis")
other_fold_classes <- c("Chaperone","Folding enzyme","Organelle-specific protein degradation","Maturation and folding of specific substrates")

x[,category:=NA_character_]
x[branch=="Ubiquitin Proteasome System" & class %in% ups_main,category:="UPS machinery"]
x[branch=="Ubiquitin Proteasome System" & class=="Ubiquitin and UBL proteins" & group %in% ups_mod_groups,category:="Ubiquitin/UBL modifiers"]
x[branch=="Ubiquitin Proteasome System" & class=="Ubiquitin and UBL binding" & group %in% ups_bind_groups,category:="UPS-associated binding regulators"]
x[branch=="Autophagy-Lysosome Pathway" & class %in% alp_classes,category:="Autophagy machinery"]
x[branch=="Autophagy-Lysosome Pathway" & class=="Lysosomal catabolism" & group %in% alp_lys_groups,category:="Lysosomal protein degradation/acidification"]
x[branch %in% other_fold_branches & class %in% other_fold_classes,category:="Folding/chaperone/organelle QC"]
# Exclude unknown-specificity labels and upstream of autophagy initiation; these are broad regulators.
x[!is.na(category) & grepl("^Specific function .* unknown$|^Specific role .* unknown$",group,ignore.case=TRUE),category:=NA_character_]
x[!is.na(category) & branch=="Autophagy-Lysosome Pathway" & grepl("upstream",group,ignore.case=TRUE),category:=NA_character_]
x[,selected:=!is.na(category)]
x[,selection_rule:=fifelse(selected,paste0("PN4.3.4 direct machinery: ",category),"Excluded / outside M06 direct machinery")]
fwrite(x[,.(record_id,entrez,source_symbol,uniprot,branch,class,group,type,subtype,category,selected,selection_rule)],file.path(OUT,"01_all_annotations_decisions.tsv"),sep="\t")
classqc <- x[,.(n_annotations=.N,n_genes=uniqueN(source_symbol),n_selected=sum(selected)),by=.(branch,class,group)][order(branch,class,group)]
fwrite(classqc,file.path(OUT,"02_classification_QC.tsv"),sep="\t")
cat("Included evidence records:",sum(x$selected),"; source symbols:",uniqueN(x[selected==TRUE,source_symbol]),"\n")

cat("\n========== 3. Standardize gene IDs =========\n")
map <- fread(file.path(BASE,"03_pair_reference/STRING/01_STRING_gene_mapping.tsv"))
stopifnot(all(c("gene_id","gene") %in% names(map)),nrow(map)==19476L,!anyDuplicated(map$gene),!anyDuplicated(map$gene_id))
# UNIQUE has Entrez, Ensembl, HGNC identifiers for an independent mapping crosscheck.
u <- as.data.table(read_excel(file,sheet="UNIQUE",.name_repair="unique"))
ucols <- names(u)
u_gene <- grep("^Gene ID",ucols,value=TRUE)[1]; u_sym <- grep("^Gene Symbol",ucols,value=TRUE)[1]
stopifnot(length(u_gene)==1L,length(u_sym)==1L,!is.na(u_gene),!is.na(u_sym))
u <- unique(u[,.(entrez=trimws(as.character(get(u_gene))),unique_symbol=trimws(as.character(get(u_sym))))])
u <- u[grepl("^[0-9]+$",entrez) & nzchar(unique_symbol)]
u_bad <- u[,.(n=uniqueN(unique_symbol)),by=entrez][n>1L]
fwrite(merge(u_bad,u,by="entrez",all.x=TRUE),file.path(OUT,"03_ambiguous_UNIQUE_ID.tsv"),sep="\t")
u <- u[!entrez %in% u_bad$entrez]; stopifnot(!anyDuplicated(u$entrez))

selected <- copy(x[selected==TRUE])
ids <- unique(selected[!is.na(entrez) & grepl("^[0-9]+$",entrez),entrez])
conv <- as.data.table(AnnotationDbi::select(org.Hs.eg.db,keys=ids,keytype="ENTREZID",columns="SYMBOL"))
setnames(conv,c("ENTREZID","SYMBOL"),c("entrez","current_symbol"))
conv <- unique(conv[!is.na(current_symbol)])
ambig <- conv[,.(n=uniqueN(current_symbol)),by=entrez][n>1L]
fwrite(merge(ambig,conv,by="entrez",all.x=TRUE),file.path(OUT,"04_ambiguous_Entrez_ID.tsv"),sep="\t")
conv <- conv[!entrez %in% ambig$entrez];stopifnot(!anyDuplicated(conv$entrez))
selected <- merge(selected,conv,by="entrez",all.x=TRUE,sort=FALSE)
selected <- merge(selected,u[,.(entrez,unique_symbol)],by="entrez",all.x=TRUE,sort=FALSE)

# Resolve only when background identities are coherent. Prefer current Entrez symbol.
selected[,candidate_current:=fifelse(current_symbol %in% map$gene,current_symbol,NA_character_)]
selected[,candidate_original:=fifelse(source_symbol %in% map$gene,source_symbol,NA_character_)]
selected[,candidate_unique:=fifelse(unique_symbol %in% map$gene,unique_symbol,NA_character_)]
selected[,distinct_targets:=mapply(function(a,b,c)length(unique(na.omit(c(a,b,c)))),candidate_current,candidate_original,candidate_unique)]
selected[,mapping_conflict:=distinct_targets>1L]
selected[,gene:=fcoalesce(candidate_current,candidate_unique,candidate_original)]
selected[mapping_conflict==TRUE,gene:=NA_character_]
selected[,mapping_method:=fifelse(mapping_conflict,"Conflict - excluded",fifelse(!is.na(candidate_current),"Entrez-current",fifelse(!is.na(candidate_unique),"UNIQUE symbol",fifelse(!is.na(candidate_original),"Source exact","Unmatched"))))]
fwrite(selected[,.(record_id,source_symbol,entrez,current_symbol,unique_symbol,gene,mapping_method,mapping_conflict,branch,class,group,category)],file.path(OUT,"05_M06_mapping_review.tsv"),sep="\t")
fwrite(selected[is.na(gene),.(record_id,source_symbol,entrez,current_symbol,unique_symbol,mapping_method,branch,class,group,category)],file.path(OUT,"06_unmapped_selected_annotations.tsv"),sep="\t")
matched <- merge(selected[!is.na(gene)],map[,.(gene_id,gene)],by="gene",all=FALSE,sort=FALSE)
fwrite(matched[,.(gene_id,gene,source_symbol,entrez,uniprot,branch,class,group,type,subtype,category,selection_rule,mapping_method)],file.path(OUT,"07_M06_annotation_evidence.tsv"),sep="\t")

cat("\n========== 4. Build M06 module =========\n")
edges <- unique(matched[,.(gene_id,gene)])
edges[,`:=`(module="M06",module_name="Proteostasis and ubiquitination",source_database="Human Proteostasis Network",source_version="4.3.4",inclusion_rule="Curated UPS/proteasome/folding/autophagy-lysosome direct machinery")]
setcolorder(edges,c("gene_id","gene","module","module_name","source_database","source_version","inclusion_rule"));setorder(edges,gene_id)
stopifnot(!anyDuplicated(edges$gene_id))
fwrite(edges,file.path(OUT,"08_M06_gene_module_edges.tsv"),sep="\t")
master <- copy(map[,.(gene_id,gene)]);master[,M06:=as.integer(gene_id %in% edges$gene_id)];setorder(master,gene_id)
fwrite(master,file.path(OUT,"09_M06_background_master.tsv"),sep="\t")
branchqc <- matched[,.(n_evidence=.N,n_genes=uniqueN(gene)),by=.(branch,category)][order(branch,category)]
fwrite(branchqc,file.path(OUT,"10_M06_selected_branch_QC.tsv"),sep="\t");print(branchqc)

cat("\n========== 5. Overlap with M01-M05 =========\n")
refs <- list(M01="M01_SynGO/08_M01_background_master.tsv",M02="M02_EpiFactors/09_M02_background_master.tsv",M03="M03_HumanTF/10_M03_background_master.tsv",M04="M04_Neurodevelopment/06_M04_background_master.tsv",M05="M05_Cytoskeleton_Trafficking/06_M05_background_master.tsv")
root <- file.path(BASE,"05_module_analysis/01_reference")
prev <- copy(master)
for(k in names(refs)) {
  f <- file.path(root,refs[[k]]);if(!file.exists(f))stop(paste("Missing module reference:",f))
  a <- fread(f)[,.(gene_id,gene,hit=get(k))]
  stopifnot(!anyDuplicated(a$gene_id),nrow(a)==nrow(map))
  setnames(a,"hit",k);setnames(a,"gene","compare_gene")
  prev <- merge(prev,a,by="gene_id",all.x=TRUE,sort=FALSE)
  if(anyNA(prev[[k]]) || any(prev$gene!=prev$compare_gene))stop(paste("Reference mismatch:",k))
  prev[,compare_gene:=NULL]
}
ovlp <- rbindlist(lapply(names(refs),function(k) {
  a<-prev$M06==1L;b<-prev[[k]]==1L;n<-sum(a&b)
  data.table(module="M06",compare_module=k,n_M06=sum(a),n_other=sum(b),n_overlap=n,fraction_M06=n/sum(a),fraction_other=n/sum(b),jaccard=n/sum(a|b))
}))
fwrite(ovlp,file.path(OUT,"11_M06_overlap_QC.tsv"),sep="\t");print(ovlp)

cat("\n========== 6. Observed ASD / DD / Sib QC =========\n")
obs <- fread(file.path(BASE,"02_permutation/04_observed_multihit_edges.tsv"))
stopifnot(all(c("group","person_key","gene") %in% names(obs)))
obs <- merge(obs,master[,.(gene,M06)],by="gene",all.x=TRUE,sort=FALSE)
if(anyNA(obs$M06))stop("Observed genes absent from background")
obsqc <- obs[,.(n_hits=.N,n_M06_hits=sum(M06),n_genes=uniqueN(gene),n_M06_genes=uniqueN(gene[M06==1L]),n_patients=uniqueN(person_key),n_M06_patients=uniqueN(person_key[M06==1L])),by=group]
obsqc[,`:=`(hit_fraction=n_M06_hits/n_hits,patient_fraction=n_M06_patients/n_patients)]
fwrite(obsqc,file.path(OUT,"12_M06_observed_QC.tsv"),sep="\t");print(obsqc)

cat("\n========== 7. Representative gene QC =========\n")
check <- c("CUL3","CUL1","CUL2","CUL4A","RBX1","KLHL3","KLHL12","KEAP1","SPOP","FBXW7","UBE1","UBA1","UBE2D1","USP7","USP14","PSMA1","PSMB5","PSMD1","VCP","HSPA8","HSP90AA1","HSPB1","DNAJB1","P4HB","ATG5","ATG7","BECN1","MAP1LC3B","SQSTM1","LAMP2","CTSD","MTOR","RPL3","SHANK3")
checks <- merge(data.table(gene=check),master,by="gene",all.x=TRUE,sort=FALSE)
fwrite(checks,file.path(OUT,"13_M06_representative_gene_check.tsv"),sep="\t");print(checks)
qc <- data.table(module="M06",source="Human Proteostasis Network",version="4.3.4",n_DENSE_annotations=nrow(x),n_selected_annotations=sum(x$selected),n_selected_source_symbols=uniqueN(selected$source_symbol),n_module_genes=nrow(edges),n_background_genes=nrow(map),background_fraction=nrow(edges)/nrow(map),n_unmapped_selected_records=sum(is.na(selected$gene)),n_conflicting_records=sum(selected$mapping_conflict),n_overlap_any_previous=sum(prev$M06==1L & rowSums(as.matrix(prev[,names(refs),with=FALSE]))>0L))
fwrite(qc,file.path(OUT,"14_M06_mapping_QC.tsv"),sep="\t")
cat("\n=============== FINAL REPORT ===============\n");print(qc)
cat("DONE. Output:",OUT,"\n")
