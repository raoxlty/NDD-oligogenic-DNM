
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(GO.db)
  library(AnnotationDbi)
})

BASE <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/03_new_gene_pair/07_mutability_permutation")
REF <- file.path(BASE,"03_pair_reference/GO_BP/01_GO_BP_reference.rds")
OUT <- file.path(BASE,"05_module_analysis/01_reference/M05_Cytoskeleton_Trafficking")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
setDTthreads(4)

cat("\n========== 1. Define M05 anchors ==========\n")

anchors <- data.table(
  go_id=c("GO:0007010","GO:0006886","GO:0016192"),
  category=c("Cytoskeleton organization",
             "Intracellular protein transport",
             "Vesicle-mediated transport"),
  analysis=c("Core","Core","Broad extension")
)

terms <- as.data.table(AnnotationDbi::select(
  GO.db,keys=anchors$go_id,keytype="GOID",columns=c("TERM","ONTOLOGY")
))
if(anyDuplicated(terms$GOID) || !all(anchors$go_id %in% terms$GOID))
  stop("GO identifiers missing or duplicated")
if(any(terms$ONTOLOGY!="BP")) stop("Non-BP term detected")

anchors[,go_term:=terms$TERM[match(go_id,terms$GOID)]]
fwrite(anchors,file.path(OUT,"01_M05_anchor_definition.tsv"),sep="\t")
print(anchors)

core_go <- anchors[analysis=="Core",go_id]
all_go <- anchors$go_id

cat("\n========== 2. Read GO reference ==========\n")

stopifnot(file.exists(REF))
obj <- readRDS(REF)
stopifnot(is.list(obj),
          all(c("matrix","genes","gene_id","go_terms") %in% names(obj)))

W <- obj$matrix
if(nrow(W)!=19476L && ncol(W)==19476L) W <- t(W)
stopifnot(nrow(W)==19476L,
          ncol(W)==length(obj$go_terms),
          length(obj$genes)==nrow(W),
          length(obj$gene_id)==nrow(W))

map <- fread(file.path(BASE,"03_pair_reference/STRING",
                       "01_STRING_gene_mapping.tsv"))
stopifnot(nrow(map)==19476L,
          all(c("gene_id","gene") %in% names(map)),
          !anyDuplicated(map$gene_id),!anyDuplicated(map$gene))

ref_genes <- as.character(obj$genes)
ref_ids <- as.integer(obj$gene_id)
idx <- match(ref_ids,map$gene_id)

stopifnot(!anyNA(idx),!anyDuplicated(ref_ids),
          !anyDuplicated(ref_genes),
          identical(ref_genes,as.character(map$gene[idx])))

# The reference has no matrix dimnames: restore from its own metadata.
rownames(W) <- ref_genes
colnames(W) <- as.character(obj$go_terms)
stopifnot(!anyDuplicated(colnames(W)),
          all(all_go %in% colnames(W)))

W <- W[match(map$gene,rownames(W)),,drop=FALSE]
cat("Reference dimensions:",nrow(W),"x",ncol(W),"\n")
cat("All GO anchor columns found.\n")
cat("Gene identifiers validated against STRING background.\n")

cat("\n========== 3. Extract GO membership ==========\n")

# Ancestor-expanded weighted GO reference:
# positive element = gene is annotated to this GO term or descendants.
sub <- as.matrix(W[,all_go,drop=FALSE])
if(anyNA(sub) || any(sub<0)) stop("Invalid GO matrix weights")

member <- sub>0
storage.mode(member) <- "integer"

core <- as.integer(rowSums(member[,core_go,drop=FALSE])>0L)
broad <- as.integer(rowSums(member[,all_go,drop=FALSE])>0L)

master <- copy(map[,.(gene_id,gene)])
master[,`:=`(M05=core,M05_broad=broad)]
for(g in all_go) master[,(g):=member[,g]]
setorder(master,gene_id)

cat("M05 core genes:",sum(core),"\n")
cat("M05 broad genes:",sum(broad),"\n")
cat("Broad-only genes:",sum(broad)-sum(core),"\n")

cat("\n========== 4. GO anchor QC ==========\n")

anchor_qc <- rbindlist(lapply(seq_len(nrow(anchors)),function(i) {
  g <- anchors$go_id[i]
  z <- member[,g]==1L
  others <- setdiff(all_go,g)
  other_hit <- rowSums(member[,others,drop=FALSE])>0
  previous <- if(i==1L) rep(FALSE,nrow(map)) else
    rowSums(member[,all_go[seq_len(i-1L)],drop=FALSE])>0

  data.table(
    go_id=g,category=anchors$category[i],
    analysis=anchors$analysis[i],
    n_genes=sum(z),
    n_exclusive_all_anchors=sum(z & !other_hit),
    n_incremental=sum(z & !previous),
    n_shared=sum(z & other_hit)
  )
}))
anchor_qc[,fraction_of_broad:=n_genes/sum(broad)]
fwrite(anchor_qc,file.path(OUT,"02_M05_anchor_QC.tsv"),sep="\t")
print(anchor_qc)

evidence <- rbindlist(lapply(all_go,function(g) {
  ix <- which(member[,g]==1L)
  data.table(gene_id=map$gene_id[ix],gene=map$gene[ix],
             go_id=g,go_term=anchors[go_id==g,go_term],
             analysis=anchors[go_id==g,analysis],
             inclusion_rule="Positive membership in ancestor-expanded GO BP reference")
}))
fwrite(evidence,file.path(OUT,"03_M05_GO_annotation_evidence.tsv"),sep="\t")

cat("\n========== 5. Save M05 gene sets ==========\n")

make_edges <- function(flag,mod,label,rule) {
  z <- master[get(flag)==1L,.(gene_id,gene)]
  z[,`:=`(module=mod,module_name=label,
    source_database="GO Biological Process",
    inclusion_rule=rule)]
  setorder(z,gene_id)
  z
}

edges <- make_edges("M05","M05","Cytoskeleton and intracellular trafficking",
                    "GO:0007010 OR GO:0006886; descendants included")
broad_edges <- make_edges("M05_broad","M05_broad",
  "Cytoskeleton and intracellular trafficking (broad)",
  "M05 core OR GO:0016192; descendants included")

fwrite(edges,file.path(OUT,"04_M05_gene_module_edges.tsv"),sep="\t")
fwrite(broad_edges,file.path(OUT,"05_M05_broad_gene_module_edges.tsv"),sep="\t")
fwrite(master,file.path(OUT,"06_M05_background_master.tsv"),sep="\t")

cat("\n========== 6. Overlap with M01 and M04 ==========\n")

m01 <- fread(file.path(BASE,"05_module_analysis/01_reference",
                       "M01_SynGO/08_M01_background_master.tsv"))
m04 <- fread(file.path(BASE,"05_module_analysis/01_reference",
                       "M04_Neurodevelopment/06_M04_background_master.tsv"))

stopifnot(all(c("gene_id","gene","M01") %in% names(m01)),
          all(c("gene_id","gene","M04","M04_broad") %in% names(m04)),
          nrow(m01)==nrow(map),nrow(m04)==nrow(map))

cmp <- merge(master[,.(gene_id,gene,M05,M05_broad)],
             m01[,.(gene_id,gene_M01=gene,M01)],by="gene_id")
cmp <- merge(cmp,m04[,.(gene_id,gene_M04=gene,M04,M04_broad)],
             by="gene_id")
stopifnot(nrow(cmp)==19476L,
          all(cmp$gene==cmp$gene_M01),
          all(cmp$gene==cmp$gene_M04),
          !anyNA(cmp[,.(M01,M04,M04_broad)]))

overlap <- rbindlist(lapply(c("M05","M05_broad"),function(m) {
  rbindlist(lapply(c("M01","M04","M04_broad"),function(other) {
    a <- cmp[[m]]==1L
    b <- cmp[[other]]==1L
    data.table(module=m,compare_module=other,
      n_module_genes=sum(a),n_other_genes=sum(b),
      n_overlap=sum(a & b),
      fraction_of_M05=sum(a & b)/sum(a),
      fraction_of_other=sum(a & b)/sum(b),
      jaccard=sum(a & b)/sum(a | b))
  }))
}))
fwrite(overlap,file.path(OUT,"07_M05_module_overlap_QC.tsv"),sep="\t")
print(overlap)

fwrite(cmp[M05==1L & M01==1L,.(gene_id,gene)],
       file.path(OUT,"08_M05_M01_shared_genes.tsv"),sep="\t")
fwrite(cmp[M05==1L & M04==1L,.(gene_id,gene)],
       file.path(OUT,"09_M05_M04_shared_genes.tsv"),sep="\t")

# More informative than pairwise overlap alone:
# unique, overlaps with one module, or overlaps with both.
comb <- cmp[M05==1L,.(n_genes=.N),by=.(M01,M04)]
setorder(comb,M01,M04)
fwrite(comb,file.path(OUT,"10_M05_overlap_combinations.tsv"),sep="\t")
print(comb)

cat("\n========== 7. Observed ASD/DD/Sib coverage ==========\n")

obs <- fread(file.path(BASE,"02_permutation",
                       "04_observed_multihit_edges.tsv"))
stopifnot(all(c("group","person_key","gene") %in% names(obs)))
obs <- merge(obs,master[,.(gene,M05,M05_broad)],by="gene",all.x=TRUE)
if(anyNA(obs$M05)) stop("Observed genes not found in background")

obs_qc <- rbindlist(lapply(c("M05","M05_broad"),function(m) {
  x <- obs[,.(group,person_key,gene,hit=get(m))]
  q <- x[,.(n_hits=.N,n_module_hits=sum(hit),
    n_genes=uniqueN(gene),
    n_module_genes=uniqueN(gene[hit==1L]),
    n_patients=uniqueN(person_key),
    n_module_patients=uniqueN(person_key[hit==1L])),by=group]
  q[,`:=`(module=m,hit_fraction=n_module_hits/n_hits,
          patient_fraction=n_module_patients/n_patients)]
  q
}))
setcolorder(obs_qc,c("module","group",setdiff(names(obs_qc),c("module","group"))))
fwrite(obs_qc,file.path(OUT,"11_M05_observed_QC.tsv"),sep="\t")
print(obs_qc)

cat("\n========== 8. Representative gene check ==========\n")

check_genes <- c(
  "ACTB","ACTG1","TUBA1A","TUBB2A","TUBB3","MAP2",
  "MAP1B","DCX","DYNLL1","DYNC1H1","KIF1A","KIF5C",
  "ARF1","RAB5A","RAB7A","RAB11A","VPS35","SNX27",
  "AP1S2","AP2M1","COPB1","CLTC",
  "SHANK3","STXBP1","SYNGAP1","CUL3","PAX6"
)
checks <- merge(data.table(gene=check_genes),
                cmp[,.(gene,M05,M05_broad,M01,M04)],
                by="gene",all.x=TRUE,sort=FALSE)
fwrite(checks,file.path(OUT,"12_M05_representative_gene_check.tsv"),sep="\t")
print(checks)

cat("\n========== 9. Final mapping QC ==========\n")

qc <- data.table(
  module=c("M05","M05_broad"),
  source="GO BP ancestor-expanded reference",
  n_background_genes=nrow(map),
  n_module_genes=c(sum(core),sum(broad)),
  background_fraction=c(mean(core),mean(broad)),
  n_anchors=c(length(core_go),length(all_go)),
  n_overlap_M01=overlap[compare_module=="M01",n_overlap],
  n_overlap_M04=overlap[compare_module=="M04",n_overlap]
)
fwrite(qc,file.path(OUT,"13_M05_mapping_QC.tsv"),sep="\t")

cat("\n================ FINAL REPORT ================\n")
print(qc)
cat("\nDONE. Output:",OUT,"\n")


