
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})

BASE <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/03_new_gene_pair/07_mutability_permutation")
RAW <- file.path(BASE,"05_module_analysis/00_raw_databases/SynGO/extracted")
OUT <- file.path(BASE,"05_module_analysis/01_reference/M01_SynGO")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
setDTthreads(4)

# ============================================================
# 1. Read SynGO 1.3 original files
# ============================================================
cat("\n========== 1. Read SynGO files ==========\n")

genes_file <- file.path(RAW,"genes.xlsx")
ann_file <- file.path(RAW,"annotations.xlsx")
ont_file <- file.path(RAW,"ontologies.xlsx")
stopifnot(file.exists(genes_file),file.exists(ann_file),file.exists(ont_file))

genes <- as.data.table(read_excel(genes_file))
ann <- as.data.table(read_excel(ann_file))
ont <- as.data.table(read_excel(ont_file))

stopifnot(all(c("hgnc_id","hgnc_symbol","ensembl_id") %in% names(genes)))
stopifnot(all(c("hgnc_id","hgnc_symbol","go_id","go_domain") %in% names(ann)))
stopifnot(all(c("id","domain","parent_id") %in% names(ont)))

for(v in c("hgnc_id","hgnc_symbol","ensembl_id")) genes[,(v):=trimws(as.character(get(v)))]
for(v in c("hgnc_id","hgnc_symbol","go_id","go_domain")) ann[,(v):=trimws(as.character(get(v)))]

cat("SynGO gene records:",nrow(genes),"\n")
cat("SynGO annotation records:",nrow(ann),"\n")
cat("SynGO ontology terms:",nrow(ont),"\n")

# ============================================================
# 2. Define valid SynGO annotations
# ============================================================
cat("\n========== 2. Filter valid annotations ==========\n")

ann <- ann[go_domain %in% c("BP","CC") &
           !is.na(hgnc_id) & nzchar(hgnc_id) &
           !is.na(go_id) & nzchar(go_id)]

# Only use GO terms belonging to the downloaded SynGO ontology
ont_ids <- unique(as.character(ont$id))
ann[,in_syngo_ontology:=go_id %in% ont_ids]

invalid_terms <- unique(ann[in_syngo_ontology==FALSE,
                             .(go_id,go_domain)])
fwrite(invalid_terms,file.path(OUT,"01_unmatched_GO_terms.tsv"),sep="\t")

ann <- ann[in_syngo_ontology==TRUE]
stopifnot(nrow(ann)>0L)

cat("Valid annotation records:",nrow(ann),"\n")
cat("Annotated HGNC IDs:",uniqueN(ann$hgnc_id),"\n")
cat("BP records:",sum(ann$go_domain=="BP"),"\n")
cat("CC records:",sum(ann$go_domain=="CC"),"\n")

# ============================================================
# 3. Standardize HGNC IDs and symbols
# ============================================================
cat("\n========== 3. Standardize genes ==========\n")

gene_map <- unique(genes[
  !is.na(hgnc_id) & nzchar(hgnc_id),
  .(hgnc_id,hgnc_symbol,ensembl_id)
])

# Do not silently choose between conflicting HGNC records
conflicts <- gene_map[,.(n_symbols=uniqueN(hgnc_symbol[!is.na(hgnc_symbol)]),
                          n_ensembl=uniqueN(ensembl_id[!is.na(ensembl_id)])),
                      by=hgnc_id][n_symbols>1L | n_ensembl>1L]
fwrite(conflicts,file.path(OUT,"02_conflicting_HGNC_records.tsv"),sep="\t")
if(nrow(conflicts)>0L)
  stop("Conflicting HGNC mapping records; inspect 02_conflicting_HGNC_records.tsv")

gene_map <- unique(gene_map,by="hgnc_id")

# Use HGNC ID rather than annotation-table symbol for matching
annotated <- merge(ann,gene_map,by="hgnc_id",all.x=TRUE,
                   suffixes=c("_annotation",""),sort=FALSE)

unmatched_ids <- unique(annotated[
  is.na(hgnc_symbol) | !nzchar(hgnc_symbol),
  .(hgnc_id)
])
fwrite(unmatched_ids,file.path(OUT,"03_unmatched_HGNC_ids.tsv"),sep="\t")

annotated <- annotated[!is.na(hgnc_symbol) & nzchar(hgnc_symbol)]
annotated[,gene:=hgnc_symbol]

# Save original annotation-level evidence
fwrite(annotated,file.path(OUT,"04_SynGO_annotation_evidence.tsv"),
       sep="\t")

cat("Mapped HGNC IDs:",uniqueN(annotated$hgnc_id),"\n")
cat("Unique gene symbols:",uniqueN(annotated$gene),"\n")

# ============================================================
# 4. Match the 19,476-gene analysis background
# ============================================================
cat("\n========== 4. Match analysis background ==========\n")

map_file <- file.path(BASE,"03_pair_reference/STRING",
                      "01_STRING_gene_mapping.tsv")
map <- fread(map_file)

stopifnot(all(c("gene_id","gene") %in% names(map)),
          !anyDuplicated(map$gene),
          !anyDuplicated(map$gene_id),
          nrow(map)==19476L)

source_genes <- unique(annotated[
  ,.(hgnc_id,gene,ensembl_id)
])

# Match by exact canonical symbol from the SynGO genes table
matched <- merge(source_genes,map[,.(gene_id,gene)],
                 by="gene",all=FALSE,sort=FALSE)

# Check whether different HGNC IDs map to one background symbol
ambig <- matched[,.(n_hgnc=uniqueN(hgnc_id)),by=gene][n_hgnc>1L]
fwrite(ambig,file.path(OUT,"05_ambiguous_background_matches.tsv"),
       sep="\t")
if(nrow(ambig)>0L)
  stop("Ambiguous background matches; inspect QC file")

unmatched <- source_genes[!gene %in% matched$gene]
fwrite(unmatched,file.path(OUT,"06_unmatched_background_genes.tsv"),
       sep="\t")

edges <- unique(matched[,.(gene_id,gene,hgnc_id,ensembl_id)])
edges[,`:=`(
  module="M01",
  module_name="Synaptic function",
  source_database="SynGO",
  source_version="1.3",
  inclusion_rule="Direct expert-curated SynGO BP or CC annotation"
)]

setcolorder(edges,c("gene_id","gene","module","module_name",
                    "hgnc_id","ensembl_id","source_database",
                    "source_version","inclusion_rule"))
setorder(edges,gene_id)

fwrite(edges,file.path(OUT,"07_M01_gene_module_edges.tsv"),sep="\t")

cat("Background genes:",nrow(map),"\n")
cat("M01 mapped genes:",nrow(edges),"\n")
cat("Unmatched source genes:",nrow(unmatched),"\n")

# ============================================================
# 5. Full background master
# ============================================================
cat("\n========== 5. Build master table ==========\n")

master <- copy(map[,.(gene_id,gene)])
master[,M01:=as.integer(gene_id %in% edges$gene_id)]
setorder(master,gene_id)

fwrite(master,file.path(OUT,"08_M01_background_master.tsv"),sep="\t")

# ============================================================
# 6. QC: source and mapping
# ============================================================
cat("\n========== 6. Mapping QC ==========\n")

qc <- data.table(
  module="M01",
  module_name="Synaptic function",
  source="SynGO",
  source_version="1.3",
  n_genes_file=uniqueN(genes$hgnc_id),
  n_valid_annotations=nrow(ann),
  n_annotated_source_genes=uniqueN(ann$hgnc_id),
  n_converted_source_genes=uniqueN(source_genes$hgnc_id),
  n_background_genes=nrow(map),
  n_module_genes=nrow(edges),
  background_fraction=nrow(edges)/nrow(map),
  source_mapping_fraction=nrow(edges)/nrow(source_genes),
  n_unmatched_source_genes=nrow(unmatched)
)

fwrite(qc,file.path(OUT,"09_M01_mapping_QC.tsv"),sep="\t")

# ============================================================
# 7. QC: ASD / DD / Sib observed coverage
# ============================================================
cat("\n========== 7. Observed coverage QC ==========\n")

obs_file <- file.path(BASE,"02_permutation",
                      "04_observed_multihit_edges.tsv")
obs <- fread(obs_file)

stopifnot(all(c("group","person_key","gene") %in% names(obs)))

obs <- merge(obs,master[,.(gene,M01)],by="gene",all.x=TRUE,sort=FALSE)
if(anyNA(obs$M01)) stop("Some observed genes are absent from background")

obs_qc <- obs[,.(n_hits=.N,
  n_M01_hits=sum(M01),
  n_genes=uniqueN(gene),
  n_M01_genes=uniqueN(gene[M01==1L]),
  n_patients=uniqueN(person_key),
  n_M01_patients=uniqueN(person_key[M01==1L])
),by=group]

obs_qc[,`:=`(
  hit_fraction=n_M01_hits/n_hits,
  gene_fraction=n_M01_genes/n_genes,
  patient_fraction=n_M01_patients/n_patients
)]

fwrite(obs_qc,file.path(OUT,"10_M01_observed_QC.tsv"),sep="\t")

# ============================================================
# 8. Representative gene checks
# ============================================================
cat("\n========== 8. Representative genes ==========\n")

check_genes <- c("SHANK1","SHANK2","SHANK3","SYNGAP1",
                 "NRXN1","NLGN3","DLG4","GRIN2B",
                 "STXBP1","SYN1","SNAP25","CUL3")

checks <- master[gene %in% check_genes]
checks <- merge(data.table(gene=check_genes),checks,
                by="gene",all.x=TRUE,sort=FALSE)

fwrite(checks,file.path(OUT,"11_M01_representative_gene_check.tsv"),
       sep="\t")

# ============================================================
# 9. Final summary
# ============================================================
cat("\n================ FINAL REPORT ================\n")
print(qc)
cat("\nObserved coverage:\n")
print(obs_qc)
cat("\nRepresentative genes:\n")
print(checks)

cat("\nDONE\nOutput directory:",OUT,"\n")
