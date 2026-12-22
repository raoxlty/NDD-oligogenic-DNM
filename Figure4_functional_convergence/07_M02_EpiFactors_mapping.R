
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

BASE <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/03_new_gene_pair/07_mutability_permutation")
RAW <- file.path(BASE,"05_module_analysis/00_raw_databases/EpiFactors")
OUT <- file.path(BASE,"05_module_analysis/01_reference/M02_EpiFactors")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
setDTthreads(4)

# ============================================================
# 1. Read EpiFactors v2.1
# ============================================================
cat("\n========== 1. Read EpiFactors ==========\n")

pf <- file.path(RAW,"epifactors_v2.1_proteins.csv")
cf <- file.path(RAW,"epifactors_v2.1_complexes.csv")
stopifnot(file.exists(pf),file.exists(cf))

p <- fread(pf,na.strings=c("","NA"))
cx <- fread(cf,na.strings=c("","NA"))

required <- c("Id","HGNC_symbol","HGNC_ID","GeneID",
              "GeneTag","GeneDesc","Function","Modification","Complex_name")
stopifnot(all(required %in% names(p)))
stopifnot(all(c("Complex_name","Protein","Function") %in% names(cx)))

cat("Protein records:",nrow(p),"\n")
cat("Complex records:",nrow(cx),"\n")

# ============================================================
# 2. Review original functional classifications
# ============================================================
cat("\n========== 2. Functional classifications ==========\n")

for(v in c("GeneTag","GeneDesc","Function","Modification"))
  p[,(v):=as.character(get(v))]

p[,source_function:=fifelse(is.na(Function),"",Function)]
p[,source_modification:=fifelse(is.na(Modification),"",Modification)]
p[,source_complex:=fifelse(is.na(Complex_name),"",Complex_name)]

function_counts <- p[,.(n_proteins=.N),by=.(Function,Modification)]
setorder(function_counts,-n_proteins)
fwrite(function_counts,file.path(OUT,"01_function_classifications.tsv"),sep="\t")

# ============================================================
# 3. Define chromatin-specific eligibility
# ============================================================
cat("\n========== 3. Select chromatin-related proteins ==========\n")

# Specific chromatin/DNA/histone processes.
# Do NOT include generic RNA modification or RNA processing.
chromatin_regex <- paste(c(
  "chromatin",
  "nucleosom",
  "histone",
  "epigenetic",
  "DNA methyl",
  "DNA demethyl",
  "DNA hydroxymethyl",
  "heterochromatin",
  "euchromatin"
),collapse="|")

p[,functional_evidence:=paste(source_function,source_modification,sep=" | ")]
p[,function_match:=grepl(chromatin_regex,functional_evidence,
                         ignore.case=TRUE)]

# Complex labels are supplementary evidence, not automatic inclusion.
p[,complex_match:=grepl(
  "chromatin|nucleosom|SWI/SNF|BAF complex|PRC1|PRC2|polycomb|COMPASS",
  source_complex,ignore.case=TRUE)]

p[,selection_rule:=fifelse(
  function_match,
  "Explicit chromatin/DNA/histone functional annotation",
  "Not selected by strict functional rule"
)]

p[,polycomb_match:=grepl("Polycomb group|PcG protein",Function,ignore.case=TRUE)]
p[,selected_M02:=function_match | polycomb_match]
p[,selection_rule:=fifelse(function_match,
  "Explicit chromatin/DNA/histone annotation",
  fifelse(polycomb_match,"Polycomb group chromatin regulator","Not selected"))]

# Complete source classification is retained for auditing.
fwrite(p,file.path(OUT,"02_all_protein_selection.tsv"),sep="\t")

cat("All proteins:",nrow(p),"\n")
cat("Strict functional candidates:",sum(p$selected_M02),"\n")
cat("Complex-name matches:",sum(p$complex_match),"\n")
cat("Complex-only review candidates:",
    sum(p$complex_match & !p$selected_M02),"\n")

review <- p[complex_match & !selected_M02]
fwrite(review,file.path(OUT,"03_complex_only_review.tsv"),sep="\t")

# ============================================================
# 4. Map Entrez IDs to current gene symbols
# ============================================================
cat("\n========== 4. Standardize gene identifiers ==========\n")

p[,source_gene:=trimws(as.character(HGNC_symbol))]
p[,entrez:=trimws(as.character(GeneID))]
p[entrez %in% c("#","NA",""),entrez:=NA_character_]
p[,entrez:=sub("\\.0$","",entrez)]

valid_entrez <- unique(p[!is.na(entrez) & grepl("^[0-9]+$",entrez),entrez])
conv <- as.data.table(AnnotationDbi::select(
  org.Hs.eg.db,keys=valid_entrez,
  keytype="ENTREZID",columns="SYMBOL"
))
setnames(conv,c("ENTREZID","SYMBOL"),c("entrez","mapped_gene"))
conv <- unique(conv[!is.na(mapped_gene) & nzchar(mapped_gene)])

ambig <- conv[,.(n_symbols=uniqueN(mapped_gene)),by=entrez][n_symbols>1L]
fwrite(merge(ambig,conv,by="entrez",all.x=TRUE),
       file.path(OUT,"04_ambiguous_Entrez_mappings.tsv"),sep="\t")

conv <- conv[!entrez %in% ambig$entrez]
stopifnot(!anyDuplicated(conv$entrez))

p <- merge(p,conv,by="entrez",all.x=TRUE,sort=FALSE)

# ============================================================
# 5. Match the 19,476-gene analysis background
# ============================================================
cat("\n========== 5. Match analysis background ==========\n")

map <- fread(file.path(BASE,"03_pair_reference/STRING",
                       "01_STRING_gene_mapping.tsv"))
stopifnot(all(c("gene_id","gene") %in% names(map)),
          !anyDuplicated(map$gene),
          nrow(map)==19476L)

# Primary: Entrez-converted symbol; fallback: exact source HGNC symbol.
p[,gene:=mapped_gene]
p[is.na(gene) | !gene %in% map$gene,gene:=source_gene]
p[is.na(gene) | !gene %in% map$gene,gene:=NA_character_]

p[,mapping_method:=fifelse(
  !is.na(mapped_gene) & gene==mapped_gene,"Entrez-to-symbol",
  fifelse(!is.na(gene),"Exact source symbol","Unmatched")
)]

# Avoid silently accepting mappings with inconsistent available evidence.
p[,symbol_discordant:=!is.na(mapped_gene) &
  !is.na(source_gene) & mapped_gene!=source_gene]

mapping_review <- p[
  symbol_discordant | is.na(gene) | entrez %in% ambig$entrez,
  .(Id,source_gene,entrez,mapped_gene,gene,mapping_method,
    symbol_discordant,selected_M02,Function,Modification)
]
fwrite(mapping_review,file.path(OUT,"05_mapping_review.tsv"),sep="\t")

# A genuinely ambiguous Entrez mapping is not automatically accepted.
p[entrez %in% ambig$entrez,gene:=NA_character_]

selected <- p[selected_M02==TRUE]
unmatched <- selected[is.na(gene)]
fwrite(unmatched,file.path(OUT,"06_unmatched_selected_proteins.tsv"),sep="\t")

mapped <- merge(selected[!is.na(gene)],map[,.(gene_id,gene)],
                by="gene",all=FALSE,sort=FALSE)

# Preserve every source evidence record.
fwrite(mapped,file.path(OUT,"07_M02_annotation_evidence.tsv"),sep="\t")

edges <- unique(mapped[,.(gene_id,gene)])
edges[,`:=`(
  module="M02",
  module_name="Chromatin and epigenetic regulation",
  source_database="EpiFactors",
  source_version="2.1",
  inclusion_rule="Explicit chromatin/DNA/histone functional annotation"
)]
setcolorder(edges,c("gene_id","gene","module","module_name",
                    "source_database","source_version","inclusion_rule"))
setorder(edges,gene_id)

fwrite(edges,file.path(OUT,"08_M02_gene_module_edges.tsv"),sep="\t")

master <- copy(map[,.(gene_id,gene)])
master[,M02:=as.integer(gene_id %in% edges$gene_id)]
setorder(master,gene_id)
fwrite(master,file.path(OUT,"09_M02_background_master.tsv"),sep="\t")

# ============================================================
# 6. Complex table: independent reference QC
# ============================================================
cat("\n========== 6. Complex reference QC ==========\n")

complex_summary <- cx[,.(n_complex_records=.N,
  n_unique_complexes=uniqueN(Complex_name)),by=Group_name]
setorder(complex_summary,-n_complex_records)
fwrite(complex_summary,file.path(OUT,"10_complex_reference_summary.tsv"),
       sep="\t")

# Keep complete complex records; do not infer genes by splitting
# composite names such as "SMARCA5/SNF2H".
fwrite(cx,file.path(OUT,"11_complex_reference_original.tsv"),sep="\t")

# ============================================================
# 7. QC: source and mapping
# ============================================================
cat("\n========== 7. Mapping QC ==========\n")

qc <- data.table(
  module="M02",
  source="EpiFactors",
  version="2.1",
  n_source_records=nrow(p),
  n_source_symbols=uniqueN(p$source_gene),
  n_strict_candidate_records=sum(p$selected_M02),
  n_strict_candidate_genes=uniqueN(selected$source_gene),
  n_mapped_module_genes=nrow(edges),
  n_background_genes=nrow(map),
  background_fraction=nrow(edges)/nrow(map),
  n_unmatched_candidate_records=nrow(unmatched),
  n_complex_only_review_records=nrow(review),
  n_symbol_discordant_records=sum(p$symbol_discordant,na.rm=TRUE)
)
fwrite(qc,file.path(OUT,"12_M02_mapping_QC.tsv"),sep="\t")

# ============================================================
# 8. QC: ASD / DD / Sib observed coverage
# ============================================================
cat("\n========== 8. Observed coverage ==========\n")

obs <- fread(file.path(BASE,"02_permutation",
                       "04_observed_multihit_edges.tsv"))
stopifnot(all(c("group","person_key","gene") %in% names(obs)))

obs <- merge(obs,master[,.(gene,M02)],by="gene",all.x=TRUE,sort=FALSE)
if(anyNA(obs$M02)) stop("Observed genes missing from background")

obs_qc <- obs[,.(n_hits=.N,
  n_M02_hits=sum(M02),
  n_genes=uniqueN(gene),
  n_M02_genes=uniqueN(gene[M02==1L]),
  n_patients=uniqueN(person_key),
  n_M02_patients=uniqueN(person_key[M02==1L])
),by=group]

obs_qc[,`:=`(
  hit_fraction=n_M02_hits/n_hits,
  gene_fraction=n_M02_genes/n_genes,
  patient_fraction=n_M02_patients/n_patients
)]
fwrite(obs_qc,file.path(OUT,"13_M02_observed_QC.tsv"),sep="\t")

# ============================================================
# 9. Representative gene check
# ============================================================
cat("\n========== 9. Representative genes ==========\n")

check_genes <- c("CHD8","CHD7","ARID1B","SMARCA4","SMARCB1",
                 "KMT2A","KMT2D","SETD1A","KDM5C","EZH2",
                 "DNMT3A","TET2","MECP2","ASH1L","A1CF")

checks <- merge(data.table(gene=check_genes),
                master,by="gene",all.x=TRUE,sort=FALSE)
fwrite(checks,file.path(OUT,"14_M02_representative_gene_check.tsv"),
       sep="\t")

cat("\n================ FINAL REPORT ================\n")
print(qc)
cat("\nObserved coverage:\n");print(obs_qc)
cat("\nRepresentative genes:\n");print(checks)

cat("\nTop original function categories:\n")
print(head(function_counts,20))

cat("\nDONE. Output:",OUT,"\n")

