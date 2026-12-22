
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(GO.db)
  library(AnnotationDbi)
})

BASE <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/03_new_gene_pair/07_mutability_permutation")
REF <- file.path(BASE,"03_pair_reference/GO_BP/01_GO_BP_reference.rds")
OUT <- file.path(BASE,"05_module_analysis/01_reference/M04_Neurodevelopment")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
setDTthreads(4)

# If a reference matrix has no row identifiers, do NOT assume its order.
# Such a case requires checking the original reference-building script.
ALLOW_UNNAMED_ROWS <- FALSE

cat("\n========== 1. Define M04 anchors ==========\n")

anchors <- data.table(
  go_id=c("GO:0061351","GO:0048664","GO:0030182",
          "GO:0048666","GO:0001764","GO:0007411",
          "GO:0007409","GO:0048667"),
  category=c("Neural precursor proliferation","Neuron fate determination",
             "Neuron differentiation","Neuron development",
             "Neuron migration","Axon guidance",
             "Axonogenesis","Neuronal morphogenesis")
)
broad_go <- "GO:0022008"
all_go <- c(anchors$go_id,broad_go)

terms <- AnnotationDbi::select(GO.db,keys=all_go,
                               keytype="GOID",columns=c("TERM","ONTOLOGY"))
setDT(terms)
if(anyDuplicated(terms$GOID)) stop("GO.db returned nonunique GO IDs")
if(!all(all_go %in% terms$GOID)) stop("Some GO IDs are missing in GO.db")
if(any(terms$ONTOLOGY!="BP")) stop("Non-BP GO term detected")
anchors <- merge(anchors,terms[,.(go_id=GOID,go_term=TERM)],
                 by="go_id",sort=FALSE)
anchors <- anchors[match(anchors$go_id,all_go)]
fwrite(anchors,file.path(OUT,"01_M04_anchor_definition.tsv"),sep="\t")
print(anchors)

cat("\n========== 2. Load GO reference ==========\n")

stopifnot(file.exists(REF))
obj <- readRDS(REF)
cat("RDS top-level class:",paste(class(obj),collapse=", "),"\n")
if(is.list(obj)) cat("RDS top-level fields:",
                      paste(names(obj),collapse=", "),"\n")

# Locate the largest gene-by-GO numeric matrix without assuming field name.
find_matrices <- function(x,path="root",depth=0L) {
  result <- list()
  if(inherits(x,"Matrix") || is.matrix(x)) {
    if(length(dim(x))==2L && (is.numeric(x) || inherits(x,"Matrix")))
      result[[length(result)+1L]] <- list(path=path,value=x)
    return(result)
  }
  if(is.list(x) && depth<3L) {
    for(i in seq_along(x)) {
      nm <- names(x)[i]
      if(is.null(nm) || is.na(nm) || !nzchar(nm)) nm <- as.character(i)
      result <- c(result,find_matrices(x[[i]],paste0(path,"$",nm),depth+1L))
    }
  }
  result
}

candidates <- find_matrices(obj)
if(!length(candidates)) stop("No numeric matrix found in reference RDS")

info <- data.table(
  index=seq_along(candidates),
  path=vapply(candidates,`[[`,"", "path"),
  nrow=vapply(candidates,function(z)nrow(z$value),integer(1)),
  ncol=vapply(candidates,function(z)ncol(z$value),integer(1))
)
print(info)

ix <- which(info$nrow==19476L | info$ncol==19476L)
if(!length(ix)) stop("No matrix dimension matches 19,476 genes")
ix <- ix[which.max(pmax(info$nrow[ix],info$ncol[ix]))]
W <- candidates[[ix]]$value
cat("Selected:",candidates[[ix]]$path,"\n")

if(nrow(W)!=19476L && ncol(W)==19476L) W <- t(W)
if(nrow(W)!=19476L) stop("Cannot determine gene axis")

cat("Matrix dimensions:",nrow(W),"x",ncol(W),"\n")
cat("Row names:",!is.null(rownames(W)),"\n")
cat("Column names:",!is.null(colnames(W)),"\n")

map <- fread(file.path(BASE,"03_pair_reference/STRING",
                       "01_STRING_gene_mapping.tsv"))
stopifnot(nrow(map)==19476L,all(c("gene_id","gene") %in% names(map)),
          !anyDuplicated(map$gene_id),!anyDuplicated(map$gene))

# Recover GO term IDs only when labels are unambiguous.
go_cols <- colnames(W)
if(is.null(go_cols) || !all(all_go %in% go_cols)) {
  vectors <- list()
  find_vectors <- function(x,path="root",depth=0L) {
    out <- list()
    if(is.character(x) && length(x)==ncol(W)) {
      out[[1L]] <- list(path=path,value=x)
    } else if(is.list(x) && depth<3L) {
      for(i in seq_along(x)) {
        nm <- names(x)[i]
        if(is.null(nm) || is.na(nm) || !nzchar(nm)) nm <- as.character(i)
        out <- c(out,find_vectors(x[[i]],paste0(path,"$",nm),depth+1L))
      }
    }
    out
  }
  vectors <- find_vectors(obj)
  valid <- which(vapply(vectors,function(z)
    all(all_go %in% z$value) && !anyDuplicated(z$value),logical(1)))
  if(length(valid)==1L) {
    go_cols <- vectors[[valid]]$value
    colnames(W) <- go_cols
    cat("Recovered GO labels from:",vectors[[valid]]$path,"\n")
  } else {
    cat("\nGO matrix column names (first 15):\n")
    print(head(colnames(W),15))
    stop("Cannot uniquely identify GO columns; inspect RDS structure")
  }
}
if(!all(all_go %in% colnames(W)))
  stop("Some M04 anchor terms are absent from the reference matrix")
if(anyDuplicated(colnames(W))) stop("Duplicated GO column identifiers")

# Ensure reference gene rows match the fixed STRING background.
rn <- rownames(W)
if(is.null(rn)) {
  stopifnot(length(obj$genes)==nrow(W),length(obj$gene_id)==nrow(W))
  stopifnot(!anyNA(obj$genes),!anyDuplicated(obj$genes))
  stopifnot(!anyNA(obj$gene_id),!anyDuplicated(obj$gene_id))

  ref_genes <- as.character(obj$genes)
  ref_ids <- as.integer(obj$gene_id)

  # 同时检查gene symbol与gene_id是否和固定背景完全对应
  check <- match(ref_ids,map$gene_id)
  stopifnot(!anyNA(check),identical(ref_genes,as.character(map$gene[check])))

  rownames(W) <- ref_genes
  W <- W[match(map$gene,rownames(W)),,drop=FALSE]
  cat("Recovered GO matrix rownames from obj$genes and obj$gene_id\n")
} else if(all(map$gene %in% rn) && !anyDuplicated(rn)) {
  W <- W[match(map$gene,rn),,drop=FALSE]
  cat("Matched matrix rows by gene symbols\n")
} else if(all(as.character(map$gene_id) %in% rn) && !anyDuplicated(rn)) {
  W <- W[match(as.character(map$gene_id),rn),,drop=FALSE]
  cat("Matched matrix rows by gene_id\n")
} else {
  stop("Matrix rownames cannot be matched to background gene symbols or IDs")
}
stopifnot(nrow(W)==nrow(map))

cat("\n========== 3. Extract membership ==========\n")

# Ancestor-expanded weighted GO matrix: positive value means membership.
sub <- as.matrix(W[,all_go,drop=FALSE])
if(anyNA(sub)) stop("Missing values in GO anchor columns")
if(any(sub<0)) stop("Negative GO weights detected; check reference matrix")
member <- sub>0
storage.mode(member) <- "integer"

core <- as.integer(rowSums(member[,anchors$go_id,drop=FALSE])>0L)
broad <- as.integer(core==1L | member[,broad_go]==1L)

master <- copy(map[,.(gene_id,gene)])
master[,`:=`(M04=core,M04_broad=broad)]
for(g in all_go) master[,(g):=member[,g]]
setorder(master,gene_id)

cat("Core M04 genes:",sum(core),"\n")
cat("Broad M04 genes:",sum(broad),"\n")
cat("Broad-only genes:",sum(broad)-sum(core),"\n")

# ============================================================
# 4. Anchor coverage and independent contribution
# ============================================================
cat("\n========== 4. Anchor QC ==========\n")

anch_qc <- rbindlist(lapply(seq_len(nrow(anchors)),function(i) {
  g <- anchors$go_id[i]
  z <- member[,g]==1L
  others <- setdiff(anchors$go_id,g)
  other_hits <- rowSums(member[,others,drop=FALSE])>0L
  previous <- if(i==1L) rep(FALSE,nrow(map)) else
    rowSums(member[,anchors$go_id[seq_len(i-1L)],drop=FALSE])>0L
  data.table(go_id=g,go_term=anchors$go_term[i],
             category=anchors$category[i],
             n_genes=sum(z),
             n_exclusive=sum(z & !other_hits),
             n_incremental=sum(z & !previous),
             n_shared=sum(z & other_hits))
}))
anch_qc[,fraction_of_core:=n_genes/sum(core)]
fwrite(anch_qc,file.path(OUT,"02_M04_anchor_QC.tsv"),sep="\t")
print(anch_qc)

# Long table preserving per-GO provenance.
evidence <- rbindlist(lapply(all_go,function(g) {
  idx <- which(member[,g]==1L)
  if(!length(idx)) return(NULL)
  data.table(gene_id=map$gene_id[idx],gene=map$gene[idx],
             go_id=g,go_term=terms[GOID==g,TERM],
             inclusion=if(g==broad_go)"Broad sensitivity" else "Core anchor")
}))
fwrite(evidence,file.path(OUT,"03_M04_GO_annotation_evidence.tsv"),sep="\t")

edges <- master[M04==1L,.(gene_id,gene)]
edges[,`:=`(module="M04",
  module_name="Neurogenesis and neuronal development",
  source_database="GO Biological Process",
  inclusion_rule="Union of eight selected GO BP anchors and descendants")]
fwrite(edges,file.path(OUT,"04_M04_gene_module_edges.tsv"),sep="\t")

broad_edges <- master[M04_broad==1L,.(gene_id,gene)]
broad_edges[,`:=`(module="M04_broad",
  module_name="Broad neurogenesis and neuronal development",
  source_database="GO Biological Process",
  inclusion_rule="M04 core plus GO:0022008")]
fwrite(broad_edges,file.path(OUT,"05_M04_broad_gene_module_edges.tsv"),sep="\t")

fwrite(master,file.path(OUT,"06_M04_background_master.tsv"),sep="\t")

# ============================================================
# 5. Compare with M01 SynGO
# ============================================================
cat("\n========== 5. Overlap with M01 ==========\n")

m01file <- file.path(BASE,"05_module_analysis/01_reference",
                     "M01_SynGO/08_M01_background_master.tsv")
stopifnot(file.exists(m01file))
m01 <- fread(m01file)
stopifnot(all(c("gene_id","gene","M01") %in% names(m01)),
          nrow(m01)==nrow(map))
cmp <- merge(master[,.(gene_id,gene,M04,M04_broad)],
             m01[,.(gene_id,M01)],by="gene_id")
if(anyNA(cmp$M01)) stop("Missing M01 module assignments")
if(any(cmp$gene!=map$gene[match(cmp$gene_id,map$gene_id)]))
  stop("M01 and M04 reference genes disagree")

overlap <- rbindlist(lapply(c("M04","M04_broad"),function(m) {
  a <- cmp[[m]]==1L
  b <- cmp$M01==1L
  data.table(module=m,n_module_genes=sum(a),n_M01_genes=sum(b),
    n_overlap=sum(a & b),
    fraction_of_module_overlap=sum(a & b)/sum(a),
    fraction_of_M01_overlap=sum(a & b)/sum(b),
    jaccard=sum(a & b)/sum(a | b))
}))
fwrite(overlap,file.path(OUT,"07_M04_M01_overlap_QC.tsv"),sep="\t")
fwrite(cmp[M04==1L & M01==1L],
       file.path(OUT,"08_M04_M01_shared_genes.tsv"),sep="\t")
print(overlap)

# ============================================================
# 6. Observed ASD / DD / Sib coverage
# ============================================================
cat("\n========== 6. Observed coverage ==========\n")

obs <- fread(file.path(BASE,"02_permutation",
                       "04_observed_multihit_edges.tsv"))
stopifnot(all(c("group","person_key","gene") %in% names(obs)))

obs <- merge(obs,master[,.(gene,M04,M04_broad)],by="gene",all.x=TRUE)
if(anyNA(obs$M04)) stop("Observed genes not found in background")

obs_qc <- rbindlist(lapply(c("M04","M04_broad"),function(m) {
  x <- obs[,.(group,person_key,gene,hit=get(m))]
  q <- x[,.(n_hits=.N,n_module_hits=sum(hit),
           n_genes=uniqueN(gene),
           n_module_genes=uniqueN(gene[hit==1L]),
           n_patients=uniqueN(person_key),
           n_module_patients=uniqueN(person_key[hit==1L])),by=group]
  q[,`:=`(module=m,hit_fraction=n_module_hits/n_hits,
           patient_fraction=n_module_patients/n_patients)]
  q
}),use.names=TRUE)
setcolorder(obs_qc,c("module","group",setdiff(names(obs_qc),c("module","group"))))
fwrite(obs_qc,file.path(OUT,"09_M04_observed_QC.tsv"),sep="\t")
print(obs_qc)

# ============================================================
# 7. Representative gene QC
# ============================================================
cat("\n========== 7. Representative genes ==========\n")

check <- c("PAX6","SOX2","EOMES","NEUROG2","ASCL1","NEUROD1",
           "DCX","RELN","DCC","ROBO1","SLIT2","SEMA3A",
           "NRP1","PLXNA1","TUBB3","MAP2","CUL3",
           "SHANK3","STXBP1","SYNGAP1","CHD8")

rep <- merge(data.table(gene=check),
             merge(master[,.(gene_id,gene,M04,M04_broad)],
                   m01[,.(gene_id,M01)],by="gene_id"),
             by="gene",all.x=TRUE,sort=FALSE)
fwrite(rep,file.path(OUT,"10_M04_representative_gene_check.tsv"),sep="\t")
print(rep)

# ============================================================
# 8. Final QC
# ============================================================
qc <- data.table(
  module=c("M04","M04_broad"),
  source="GO BP ancestor-expanded reference",
  n_background_genes=nrow(map),
  n_module_genes=c(sum(core),sum(broad)),
  background_fraction=c(mean(core),mean(broad)),
  n_anchors=c(nrow(anchors),nrow(anchors)+1L),
  n_M01_overlap=overlap$n_overlap
)
fwrite(qc,file.path(OUT,"11_M04_mapping_QC.tsv"),sep="\t")

cat("\n================ FINAL REPORT ================\n")
print(qc)
cat("\nDONE. Output:",OUT,"\n")

