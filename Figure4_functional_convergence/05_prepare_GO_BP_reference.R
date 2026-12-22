
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(Matrix)
})

ROOT <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/03_new_gene_pair")
BASE <- file.path(ROOT,"07_mutability_permutation")
OUT <- file.path(BASE,"03_pair_reference","GO_BP")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
setDTthreads(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK","8")))
t0 <- Sys.time()

# ===== 1. Use exactly the same gene IDs as STRING =====
map <- fread(file.path(BASE,"03_pair_reference","STRING","01_STRING_gene_mapping.tsv"))
setorder(map,gene_id)
stopifnot(identical(map$gene_id,seq_len(nrow(map))),!anyDuplicated(map$gene))

# ===== 2. GO BP annotations including ancestors =====
cat("Retrieving GO Biological Process annotations...\n")
raw <- AnnotationDbi::select(
  org.Hs.eg.db,keys=map$gene,
  columns=c("GOALL","ONTOLOGYALL"),keytype="SYMBOL"
)
dt <- as.data.table(raw)
dt <- unique(dt[ONTOLOGYALL=="BP" & !is.na(GOALL),
                .(gene=SYMBOL,go=GOALL)])
dt <- merge(dt,map[,.(gene,gene_id)],by="gene",sort=FALSE)
stopifnot(nrow(dt)>0)

# ===== 3. Sparse gene-by-GO matrix =====
terms <- sort(unique(dt$go))
dt[,go_id:=match(go,terms)]
n <- nrow(map); m <- length(terms)
A <- sparseMatrix(i=dt$gene_id,j=dt$go_id,x=1,
                  dims=c(n,m),dimnames=list(map$gene,terms))
A <- as(A,"dgCMatrix")

# ===== 4. Inverse-frequency weighted GO annotation =====
# Reduce dominance of general GO ancestor terms.
freq <- Matrix::colSums(A>0)
weight <- log((n+1)/(freq+1))
W <- A %*% Diagonal(x=weight)
norm <- sqrt(Matrix::rowSums(W^2))
valid <- norm>0
W <- Diagonal(x=ifelse(valid,1/pmax(norm,.Machine$double.eps),0)) %*% W
W <- as(W,"dgCMatrix")

# ===== 5. Save reference and QC =====
ref <- list(
  method="GO BP ancestor-expanded IDF-weighted cosine",
  genes=map$gene,gene_id=map$gene_id,go_terms=terms,
  annotated=valid,matrix=W,annotation_db=as.character(packageVersion("org.Hs.eg.db"))
)
saveRDS(ref,file.path(OUT,"01_GO_BP_reference.rds"),compress="gzip")

fwrite(dt[,.(gene_id,gene,go)],file.path(OUT,"02_GO_BP_annotations.tsv.gz"),sep="\t")
fwrite(data.table(gene_id=map$gene_id,gene=map$gene,annotated=valid,
                  n_terms=as.integer(Matrix::rowSums(A>0))),
       file.path(OUT,"03_GO_BP_gene_coverage.tsv"),sep="\t")

obs <- fread(file.path(BASE,"02_permutation","04_observed_multihit_edges.tsv"))
annotated_genes <- map$gene[valid]
coverage <- obs[,.(n_edges=.N,n_annotated=sum(gene %in% annotated_genes),
                    n_genes=uniqueN(gene),
                    n_annotated_genes=uniqueN(gene[gene %in% annotated_genes])),by=group]
coverage[,edge_coverage:=n_annotated/n_edges]

summary <- data.table(
  n_background=n,n_GO_terms=m,n_annotation_edges=nrow(dt),
  n_annotated_genes=sum(valid),gene_coverage=mean(valid),
  reference_MB=round(as.numeric(file.info(file.path(OUT,"01_GO_BP_reference.rds"))$size)/1024^2,2)
)
fwrite(summary,file.path(OUT,"04_GO_BP_summary.tsv"),sep="\t")
fwrite(coverage,file.path(OUT,"05_GO_BP_observed_coverage.tsv"),sep="\t")

print(summary)
print(coverage)
cat("Elapsed:",round(as.numeric(difftime(Sys.time(),t0,units="mins")),2),"min\n")

