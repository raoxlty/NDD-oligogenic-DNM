
#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

# ===== 0. Paths =====
ROOT <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/03_new_gene_pair")
BASE <- file.path(ROOT, "07_mutability_permutation")
IN <- file.path(BASE, "00_data")
OUT <- file.path(BASE, "01_mutation_rates")
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

gfile <- file.path(IN, "gnomad.v4.1.2.constraint_metrics.tsv.bgz")
afile <- file.path(IN, "02_am_fraction_overall.tsv")
efile <- file.path(ROOT, "01_data_qc/01_patient_gene_edges.csv")
stopifnot(all(file.exists(c(gfile, afile, efile))))

# ===== 1. Sib AM-P fraction =====
am <- fread(afile)
f <- am[group == "Sib", am_p_fraction]
stopifnot(length(f)==1L, is.finite(f), f>0, f<1)
cat("Sib AM-P fraction:", f, "\n")

# ===== 2. Read gnomAD v4.1.2 =====
g <- fread(gfile)
req <- c("gene","gene_id","transcript","mane_select",
         "chromosome","lof.mu","mis.mu","syn.mu")
stopifnot(all(req %in% names(g)))

cat("Original rows:", nrow(g),
    "Genes:", uniqueN(g$gene), "\n")

g[, `:=`(
  gene=toupper(trimws(as.character(gene))),
  transcript=trimws(as.character(transcript)),
  chromosome=sub("^chr", "", as.character(chromosome))
)]
g <- g[!is.na(gene) & nzchar(gene) &
       !is.na(transcript) & nzchar(transcript)]

# Retain autosomes and X; Y excluded from primary background
g <- g[chromosome %in% c(as.character(1:22), "X")]

# ===== 3. Select representative transcript =====
# Supports boolean flags and ENST transcript IDs
g[, mane_raw := trimws(as.character(mane_select))]
g[, is_mane := !is.na(mane_raw) & nzchar(mane_raw) &
     !tolower(mane_raw) %in% c("false","0","no","na",".")]

g[grepl("^ENST", mane_raw, ignore.case=TRUE),
  is_mane := sub("\\.[0-9]+$", "", mane_raw) ==
             sub("\\.[0-9]+$", "", transcript)]

g[is.na(is_mane), is_mane := FALSE]
g[, priority := as.integer(is_mane)]

# Prefer MANE; otherwise select a transcript with valid rates
g[, `:=`(
  mu_lof=as.numeric(`lof.mu`),
  mu_mis=as.numeric(`mis.mu`),
  mu_syn=as.numeric(`syn.mu`)
)]
g[, valid_rate := is.finite(mu_lof) & is.finite(mu_mis) &
                   mu_lof>=0 & mu_mis>=0]

setorder(g, gene, -priority, -valid_rate, transcript)
g <- unique(g, by="gene")

cat("Selected genes:", nrow(g),
    "MANE:", sum(g$is_mane),
    "Non-MANE:", sum(g$is_mane==FALSE), "\n")

fwrite(g[is_mane==FALSE, .(gene,gene_id,transcript,chromosome)],
       file.path(OUT,"03_non_mane_genes.tsv"),sep="\t")

# ===== 4. Mutation rates and probabilities =====
invalid <- g[valid_rate==FALSE,
             .(gene,gene_id,transcript,chromosome,mu_lof,mu_mis)]
fwrite(invalid,file.path(OUT,"03_invalid_mutation_rates.tsv"),sep="\t")

g <- g[valid_rate==TRUE]
g[, `:=`(am_p_fraction=f, mu_am_p=mu_mis*f)]
g[, mu_damaging := mu_lof+mu_am_p]
g <- g[is.finite(mu_damaging) & mu_damaging>0]
g[, sampling_prob := mu_damaging/sum(mu_damaging)]

stopifnot(!anyDuplicated(g$gene),
          all(is.finite(g$sampling_prob)),
          abs(sum(g$sampling_prob)-1)<1e-10)

# ===== 5. Observed gene matching QC =====
edges <- fread(efile,select=c("group","person_key","gene"))
edges[, gene := toupper(trimws(as.character(gene)))]
edges <- unique(edges[group %in% c("ASD","DD","Sib") &
                      !is.na(gene) & nzchar(gene)])

missing <- unique(edges[!gene %in% g$gene,.(group,gene)])
fwrite(missing,file.path(OUT,"03_unmatched_observed_genes.tsv"),sep="\t")

qc <- edges[, .(
  n_observed_genes=uniqueN(gene),
  n_matched_genes=uniqueN(gene[gene %in% g$gene]),
  n_observed_edges=.N,
  n_matched_edges=sum(gene %in% g$gene)
),by=group]

qc[, `:=`(
  gene_match_fraction=n_matched_genes/n_observed_genes,
  edge_match_fraction=n_matched_edges/n_observed_edges,
  n_background_genes=nrow(g),
  n_autosomal_genes=sum(g$chromosome %in% as.character(1:22)),
  n_X_genes=sum(g$chromosome=="X"),
  n_mane_genes=sum(g$is_mane),
  n_non_mane_genes=sum(g$is_mane==FALSE),
  am_p_fraction=f,
  probability_sum=sum(g$sampling_prob)
)]
setorder(qc,group)

# ===== 6. Save =====
keep <- c("gene","gene_id","transcript","chromosome","is_mane",
          "mu_lof","mu_mis","mu_syn","am_p_fraction",
          "mu_am_p","mu_damaging","sampling_prob")

fwrite(g[,..keep],
       file.path(OUT,"03_gene_sampling_probabilities.tsv"),sep="\t")
fwrite(qc,file.path(OUT,"03_rate_qc.tsv"),sep="\t")
fwrite(g[chromosome=="X",..keep],
       file.path(OUT,"03_X_gene_sampling_probabilities.tsv"),sep="\t")

# ===== 7. Summary =====
cat("\n========== QC ==========\n")
print(qc)
cat("\nBackground genes:",nrow(g),
    "\nAutosomal genes:",sum(g$chromosome %in% as.character(1:22)),
    "\nX genes:",sum(g$chromosome=="X"),
    "\nUnmatched observed genes:",nrow(missing),
    "\nInvalid rates:",nrow(invalid),"\n")

cat("\nSelected X-linked genes:\n")
print(g[gene %in% c("DDX3X","MECP2","WDR45","IQSEC2","CASK"),
        .(gene,chromosome,mu_lof,mu_mis,sampling_prob)])

cat("\nTop 10 sampling probabilities:\n")
print(g[order(-sampling_prob),
        .(gene,chromosome,mu_damaging,sampling_prob)][1:10])

cat("\nFinished.\n")
