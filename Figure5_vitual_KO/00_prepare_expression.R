options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(scTenifoldKnk)
  library(scTenifoldNet)
})

# 00. Configuration
ROOT <- Sys.getenv("VIRTUAL_KO_ROOT", unset = getwd())
DATA_DIR <- file.path(ROOT, "data/processed")
MANIFEST <- file.path(ROOT, "summary/16pair_paired_KO/task_manifest.csv")
OUT_DIR <- file.path(DATA_DIR, "expression5000")

N_GENES <- 5000L
QC_MIN_LIBSIZE <- 1000
QC_MIN_PCT <- 0.01
QC_MAX_MT <- 0.1

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(MANIFEST)) stop("Task manifest not found: ", MANIFEST)
manifest <- fread(MANIFEST)

required <- c("Pair_ID", "Gene_A", "Gene_B", "Cell_type")
if (!all(required %in% names(manifest))) {
  stop("Manifest missing columns: ",
       paste(setdiff(required, names(manifest)), collapse = ", "))
}

get_internal <- function(fun_name) {
  for (pkg in c("scTenifoldKnk", "scTenifoldNet")) {
    ns <- asNamespace(pkg)
    if (exists(fun_name, envir = ns, inherits = FALSE)) {
      return(get(fun_name, envir = ns, inherits = FALSE))
    }
  }
  stop("Cannot find internal function: ", fun_name)
}

scQC_fun <- get_internal("scQC")
cpm_fun <- get_internal("cpmNormalization")

cat("\n========== PREPARE EXPRESSION-RANKED BACKGROUNDS ==========\n")
cat("Selection: top", N_GENES, "by mean CPM-normalized expression\n")
cat("Expression detection filter:", QC_MIN_PCT, "\n")
cat("Eligible combinations:", uniqueN(manifest[, .(Pair_ID, Cell_type)]), "\n")

for (cell_type in sort(unique(manifest$Cell_type))) {
  cat("\n--------------------------------------------\n")
  cat("Cell type:", cell_type, "\n")

  input_file <- file.path(DATA_DIR, paste0(cell_type, "_raw_counts.rds"))
  if (!file.exists(input_file)) stop("Input matrix not found: ", input_file)

  # Only targets from eligible pair-cell combinations in the manifest are required.
  targets <- sort(unique(c(
    manifest[Cell_type == cell_type, Gene_A],
    manifest[Cell_type == cell_type, Gene_B]
  )))
  targets <- targets[!is.na(targets) & nzchar(targets)]

  counts <- readRDS(input_file)
  if (!inherits(counts, "dgCMatrix")) counts <- as(counts, "dgCMatrix")
  cat("Raw dimensions:", paste(dim(counts), collapse = " x "), "\n")
  cat("Eligible target genes:", length(targets), "\n")

  qc_counts <- scQC_fun(
    counts,
    minLibSize = QC_MIN_LIBSIZE,
    removeOutlierCells = TRUE,
    minPCT = QC_MIN_PCT,
    maxMTratio = QC_MAX_MT
  )
  rm(counts)
  gc()

  missing_targets <- setdiff(targets, rownames(qc_counts))
  if (length(missing_targets)) {
    stop(cell_type, ": eligible targets absent after QC: ",
         paste(missing_targets, collapse = ", "))
  }
  if (nrow(qc_counts) < N_GENES) {
    stop(cell_type, ": only ", nrow(qc_counts),
         " genes remain after QC; fewer than ", N_GENES, ".")
  }
  if (length(targets) > N_GENES) {
    stop(cell_type, ": eligible target count exceeds ", N_GENES, ".")
  }

  cat("QC dimensions:", paste(dim(qc_counts), collapse = " x "), "\n")
  cat("Calculating CPM-normalized expression...\n")

  # Use the same scTenifold CPM normalization as the network workflow.
  norm_counts <- cpm_fun(qc_counts)
  if (is.null(dim(norm_counts)) ||
      nrow(norm_counts) != nrow(qc_counts) ||
      ncol(norm_counts) != ncol(qc_counts)) {
    stop(cell_type, ": unexpected dimensions after CPM normalization.")
  }
  if (is.null(rownames(norm_counts)) || is.null(colnames(norm_counts))) {
    stop(cell_type, ": CPM-normalized matrix lost dimnames.")
  }

  # Rank by mean CPM-normalized expression across QC-retained cells.
  mean_expr <- Matrix::rowMeans(norm_counts)
  detected_pct <- Matrix::rowSums(qc_counts > 0) / ncol(qc_counts) * 100

  expr_tab <- data.table(
    Gene = rownames(norm_counts),
    Mean_CPM = as.numeric(mean_expr),
    Expressing_pct = as.numeric(detected_pct)
  )
  expr_tab <- expr_tab[is.finite(Mean_CPM)]
  setorder(expr_tab, -Mean_CPM, Gene)

  ranked_genes <- expr_tab$Gene

  # Force all eligible target genes into the fixed 5,000-gene background.
  # Remaining slots are filled by the highest mean CPM genes.
  selected <- unique(c(targets, setdiff(ranked_genes, targets)))
  selected <- head(selected, N_GENES)

  if (length(selected) != N_GENES) {
    stop(cell_type, ": failed to select exactly ", N_GENES, " unique genes.")
  }
  if (!all(targets %in% selected)) {
    stop(cell_type, ": not all eligible target genes were retained.")
  }

  # Preserve target-first ordering, then descending expression rank.
  expr_tab[, Selection := ifelse(Gene %in% targets, "forced_target", "expression_ranked")]
  expr_tab[, Expression_Rank := seq_len(.N)]
  expr_tab[, Selected := Gene %in% selected]
  expr_tab[, Cell_type := cell_type]

  selected_meta <- expr_tab[match(selected, Gene)]
  selected_meta[, Network_Order := seq_len(.N)]

  gene_txt <- file.path(OUT_DIR, paste0(cell_type, "_expression5000.txt"))
  gene_csv <- file.path(OUT_DIR, paste0(cell_type, "_expression5000.csv"))
  matrix_rds <- file.path(OUT_DIR, paste0(cell_type, "_expression5000_CPM.rds"))
  summary_csv <- file.path(OUT_DIR, paste0(cell_type, "_expression_ranking_all_genes.csv"))

  writeLines(selected, gene_txt)
  fwrite(selected_meta, gene_csv)
  fwrite(expr_tab, summary_csv)

  # Save the already normalized fixed matrix once. All pair/seed tasks reuse it;
  # this avoids repeating QC and CPM normalization 310 times.
  selected_norm <- norm_counts[selected, , drop = FALSE]
  saveRDS(selected_norm, matrix_rds, compress = FALSE)

  cat("Selected genes:", length(selected), "\n")
  cat("Forced targets:", length(targets), "\n")
  cat("Saved gene list:", gene_txt, "\n")
  cat("Saved normalized matrix:", matrix_rds, "\n")

  rm(qc_counts, norm_counts, mean_expr, detected_pct, expr_tab,
     selected, selected_meta, selected_norm, ranked_genes, targets)
  gc()
}

cat("\n========== EXPRESSION BACKGROUND PREPARATION COMPLETE ==========\n")
cat("Output directory:", OUT_DIR, "\n")
