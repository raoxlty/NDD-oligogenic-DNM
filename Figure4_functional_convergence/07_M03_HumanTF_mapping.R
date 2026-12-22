
#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

BASE <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/03_new_gene_pair/07_mutability_permutation")
RAW <- file.path(BASE,"05_module_analysis/00_raw_databases/HumanTF")
OUT <- file.path(BASE,"05_module_analysis/01_reference/M03_HumanTF")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
setDTthreads(4)

# ============================================================
# 1. Read Human TFs v1.01
# ============================================================
cat("\n========== 1. Read Human TF database ==========\n")

full_file <- file.path(RAW,"HumanTF_v1.01_full.csv")
names_file <- file.path(RAW,"HumanTF_v1.01_gene_names.txt")
ens_file <- file.path(RAW,"HumanTF_v1.01_ensembl_ids.txt")
stopifnot(all(file.exists(c(full_file,names_file,ens_file))))

full <- fread(full_file,check.names=FALSE,na.strings=c("","NA"))
tf_names <- trimws(readLines(names_file,warn=FALSE))
tf_ids <- trimws(readLines(ens_file,warn=FALSE))
tf_names <- unique(tf_names[nzchar(tf_names)])
tf_ids <- unique(tf_ids[nzchar(tf_ids)])

cat("Full database records:",nrow(full),"\n")
cat("Official TF gene names:",length(tf_names),"\n")
cat("Official TF identifiers:",length(tf_ids),"\n")

stopifnot(all(c("Ensembl ID","HGNC symbol","Is TF?") %in% names(full)))

# ============================================================
# 2. Extract official TF records
# ============================================================
cat("\n========== 2. Validate TF classifications ==========\n")

full[,source_symbol:=trimws(as.character(`HGNC symbol`))]
full[,source_ensembl:=sub("\\.[0-9]+$","",
                          trimws(as.character(`Ensembl ID`)))]
full[,tf_status:=trimws(as.character(`Is TF?`))]

status_counts <- full[,.(n_records=.N),by=tf_status][order(-n_records)]
fwrite(status_counts,file.path(OUT,"01_TF_classification_counts.tsv"),sep="\t")
print(status_counts)

tf_full <- unique(full[tolower(tf_status)=="yes" &
  !is.na(source_symbol) & nzchar(source_symbol),
  .(source_symbol,source_ensembl,tf_status)])

cat("TF-positive records:",nrow(tf_full),"\n")
cat("Unique TF-positive symbols:",uniqueN(tf_full$source_symbol),"\n")

# ============================================================
# 3. Audit official name and ID lists
# ============================================================
cat("\n========== 3. Audit official TF lists ==========\n")

name_table <- data.table(source_gene=tf_names)

# Do not assume the two TXT files share the same row order.
# Non-ENSG values are retained separately for auditing.
id_table <- data.table(identifier=tf_ids)
id_table[,is_ensembl:=grepl("^ENSG[0-9]+$",identifier)]

fwrite(id_table,file.path(OUT,"02_official_TF_identifiers.tsv"),sep="\t")

comparison <- data.table(
  source_gene=sort(unique(c(tf_names,tf_full$source_symbol)))
)
comparison[,in_official_names:=source_gene %in% tf_names]
comparison[,in_full_TF_yes:=source_gene %in% tf_full$source_symbol]
comparison[,in_full_nonTF:=source_gene %in%
  full[tolower(tf_status) %in% c("no","non-tf","non-tf?"),source_symbol]]

fwrite(comparison,file.path(OUT,"03_official_vs_full_comparison.tsv"),sep="\t")

discrepancies <- comparison[
  in_official_names!=in_full_TF_yes | (in_official_names & in_full_nonTF)]
fwrite(discrepancies,file.path(OUT,"04_classification_discrepancies.tsv"),sep="\t")

cat("Official-name / Full-DB discrepancies:",nrow(discrepancies),"\n")
cat("Non-Ensembl identifiers:",sum(!id_table$is_ensembl),"\n")

# ============================================================
# 4. Read fixed analysis background
# ============================================================
cat("\n========== 4. Match analysis background ==========\n")

map <- fread(file.path(BASE,"03_pair_reference/STRING",
                       "01_STRING_gene_mapping.tsv"))
stopifnot(all(c("gene_id","gene") %in% names(map)),
          nrow(map)==19476L,!anyDuplicated(map$gene),
          !anyDuplicated(map$gene_id))

# Primary mapping: exact official symbol.
primary <- merge(name_table,map[,.(gene_id,gene)],
                 by.x="source_gene",by.y="gene",all=FALSE,sort=FALSE)
primary[,mapping_method:="Official symbol exact match"]

unmatched <- name_table[!source_gene %in% primary$source_gene]

# ============================================================
# 5. Recover unmatched names using full DB Ensembl IDs
# ============================================================
cat("\n========== 5. Ensembl-based recovery ==========\n")

# Match Ensembl IDs from TF-positive Full Database records
# to current background using org.Hs.eg.db, if available.
# Only unmatched official TF names are eligible for recovery.

recovered <- data.table(
  source_gene=character(),gene_id=integer(),
  gene=character(),mapping_method=character()
)

if(nrow(unmatched)>0L && requireNamespace("org.Hs.eg.db",quietly=TRUE) &&
   requireNamespace("AnnotationDbi",quietly=TRUE)) {

  sub <- tf_full[source_symbol %in% unmatched$source_gene &
    grepl("^ENSG[0-9]+$",source_ensembl)]

  if(nrow(sub)>0L) {
    ids <- unique(sub$source_ensembl)
    conv <- as.data.table(AnnotationDbi::select(
      org.Hs.eg.db::org.Hs.eg.db,keys=ids,
      keytype="ENSEMBL",columns="SYMBOL"))
    setnames(conv,c("ENSEMBL","SYMBOL"),
             c("source_ensembl","gene"))

    conv <- unique(conv[!is.na(gene) & nzchar(gene)])
    conv[,n_symbols:=uniqueN(gene),by=source_ensembl]
    conv <- conv[n_symbols==1L,.(source_ensembl,gene)]

    recovered <- merge(sub[,.(source_gene=source_symbol,source_ensembl)],
                       conv,by="source_ensembl",all=FALSE)
    recovered <- merge(recovered,map[,.(gene_id,gene)],
                       by="gene",all=FALSE)

    # Only accept one-to-one resolution at the official TF-name level.
    recovered[,n_targets:=uniqueN(gene_id),by=source_gene]
    ambiguous <- recovered[n_targets>1L]
    fwrite(ambiguous,file.path(OUT,"05_ambiguous_recovery.tsv"),sep="\t")
    recovered <- unique(recovered[n_targets==1L,
      .(source_gene,gene_id,gene)])
    recovered[,mapping_method:="Full DB Ensembl to current symbol"]
  }
}

# ============================================================
# 6. Construct M03 gene-module mapping
# ============================================================
cat("\n========== 6. Build M03 mapping ==========\n")

primary_edges <- primary[,.(source_gene,gene_id,
                              gene=source_gene,mapping_method)]

all_mapped <- unique(rbindlist(list(primary_edges,recovered),
                               use.names=TRUE,fill=TRUE))
setorder(all_mapped,source_gene,gene_id)

# Prevent one official name from mapping to multiple background genes.
ambiguity <- all_mapped[,.(n_background=uniqueN(gene_id)),
                        by=source_gene][n_background>1L]
if(nrow(ambiguity)>0L) {
  fwrite(merge(ambiguity,all_mapped,by="source_gene"),
         file.path(OUT,"06_ambiguous_final_mappings.tsv"),sep="\t")
  stop("Ambiguous TF mappings detected")
}

remaining <- name_table[!source_gene %in% all_mapped$source_gene]
fwrite(remaining,file.path(OUT,"07_unmatched_TF_names.tsv"),sep="\t")

fwrite(all_mapped,file.path(OUT,"08_M03_mapping_evidence.tsv"),sep="\t")

edges <- unique(all_mapped[,.(gene_id,gene)])
edges[,`:=`(
  module="M03",
  module_name="Sequence-specific transcription factors",
  source_database="Human TFs",
  source_version="1.01",
  inclusion_rule="Official human TF gene-name list"
)]
setcolorder(edges,c("gene_id","gene","module","module_name",
                    "source_database","source_version","inclusion_rule"))
setorder(edges,gene_id)
stopifnot(!anyDuplicated(edges$gene_id))

fwrite(edges,file.path(OUT,"09_M03_gene_module_edges.tsv"),sep="\t")

master <- copy(map[,.(gene_id,gene)])
master[,M03:=as.integer(gene_id %in% edges$gene_id)]
setorder(master,gene_id)
fwrite(master,file.path(OUT,"10_M03_background_master.tsv"),sep="\t")

# ============================================================
# 7. Mapping QC
# ============================================================
cat("\n========== 7. Mapping QC ==========\n")

qc <- data.table(
  module="M03",
  source="Human TFs",
  version="1.01",
  n_full_database_records=nrow(full),
  n_official_TF_names=length(tf_names),
  n_official_TF_identifiers=length(tf_ids),
  n_non_Ensembl_identifiers=sum(!id_table$is_ensembl),
  n_full_TF_yes_genes=uniqueN(tf_full$source_symbol),
  n_exact_matched_names=uniqueN(primary$source_gene),
  n_recovered_names=uniqueN(recovered$source_gene),
  n_unmatched_names=nrow(remaining),
  n_background_genes=nrow(map),
  n_module_genes=nrow(edges),
  background_fraction=nrow(edges)/nrow(map),
  n_list_discrepancies=nrow(discrepancies)
)
fwrite(qc,file.path(OUT,"11_M03_mapping_QC.tsv"),sep="\t")

# ============================================================
# 8. ASD / DD / Sib observed coverage
# ============================================================
cat("\n========== 8. Observed coverage ==========\n")

obs <- fread(file.path(BASE,"02_permutation",
                       "04_observed_multihit_edges.tsv"))
stopifnot(all(c("group","person_key","gene") %in% names(obs)))

obs <- merge(obs,master[,.(gene,M03)],by="gene",all.x=TRUE)
if(anyNA(obs$M03)) stop("Observed genes absent from background")

obs_qc <- obs[,.(n_hits=.N,
  n_M03_hits=sum(M03),
  n_genes=uniqueN(gene),
  n_M03_genes=uniqueN(gene[M03==1L]),
  n_patients=uniqueN(person_key),
  n_M03_patients=uniqueN(person_key[M03==1L])
),by=group]

obs_qc[,`:=`(
  hit_fraction=n_M03_hits/n_hits,
  gene_fraction=n_M03_genes/n_genes,
  patient_fraction=n_M03_patients/n_patients
)]
fwrite(obs_qc,file.path(OUT,"12_M03_observed_QC.tsv"),sep="\t")

# ============================================================
# 9. Representative gene checks
# ============================================================
cat("\n========== 9. Representative gene checks ==========\n")

check_genes <- c("TBR1","TBR2","EOMES","PAX6","SOX2",
                 "FOXP1","FOXP2","SATB2","BCL11A","BCL11B",
                 "TCF4","MEF2C","ARX","POGZ","CHD8",
                 "KMT2A","ADNP","CTCF","REST","A1CF")

checks <- merge(data.table(gene=check_genes),
                master,by="gene",all.x=TRUE,sort=FALSE)
fwrite(checks,file.path(OUT,"13_M03_representative_gene_check.tsv"),
       sep="\t")

cat("\n================ FINAL REPORT ================\n")
print(qc)
cat("\nObserved coverage:\n");print(obs_qc)
cat("\nRepresentative genes:\n");print(checks)
cat("\nUnmatched official TF names (first 30):\n")
print(head(remaining,30))
cat("\nDONE. Output:",OUT,"\n")

