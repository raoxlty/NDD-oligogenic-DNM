options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(Matrix)
  library(scTenifoldKnk)
  library(scTenifoldNet)
  library(data.table)
})

# 01. Configuration
ROOT <- Sys.getenv("VIRTUAL_KO_ROOT", unset = getwd())
MANIFEST <- file.path(ROOT, "summary/16pair_paired_KO/task_manifest.csv")
DATA_DIR <- file.path(ROOT, "data/processed")
EXPR_DIR <- file.path(DATA_DIR, "expression5000")
OUT_ROOT <- file.path(ROOT, "result/16pair_paired_KO/batch_expression5000")

N_GENES <- 5000L
N_CORES <- as.integer(Sys.getenv("N_CORES", "16"))
N_NET <- 10L
N_CELLS <- 500L
N_COMP <- 3L
MA_DIM <- 2L

TD_K <- 3L
TD_MAX_ITER <- 1000L
TD_MAX_ERROR <- 1e-5

TASK_INDEX <- as.integer(Sys.getenv(
  "TASK_INDEX",
  Sys.getenv("SLURM_ARRAY_TASK_ID", "1")
))

# 02. Resolve package internals used by the existing workflow
get_internal <- function(fun_name) {
  for (pkg in c("scTenifoldKnk", "scTenifoldNet")) {
    ns <- asNamespace(pkg)
    if (exists(fun_name, envir = ns, inherits = FALSE)) {
      return(get(fun_name, envir = ns, inherits = FALSE))
    }
  }
  stop("Cannot find internal function: ", fun_name)
}

makeNetworks_fun <- get_internal("makeNetworks")
tensor_fun <- get_internal("tensorDecomposition")
strictDirection_fun <- get_internal("strictDirection")
manifold_fun <- get_internal("manifoldAlignment")
dRegulation_fun <- get_internal("dRegulation")

# 03. Read task manifest
if (!file.exists(MANIFEST)) stop("Task manifest not found: ", MANIFEST)
manifest <- fread(MANIFEST)

required_cols <- c("Pair_ID", "Gene_A", "Gene_B", "Cell_type")
if (!all(required_cols %in% names(manifest))) {
  stop("Manifest missing required columns: ",
       paste(setdiff(required_cols, names(manifest)), collapse = ", "))
}

seed_col <- intersect(c("Seed", "seed", "Seed_ID", "Seed_Value"), names(manifest))
if (!length(seed_col)) stop("No seed column found in task manifest.")
seed_col <- seed_col[1]

if (TASK_INDEX < 1L || TASK_INDEX > nrow(manifest)) {
  stop("TASK_INDEX out of range: ", TASK_INDEX, " / ", nrow(manifest))
}

task <- manifest[TASK_INDEX]
PAIR_ID <- as.character(task$Pair_ID)
GENE_A <- as.character(task$Gene_A)
GENE_B <- as.character(task$Gene_B)
CELL_TYPE <- as.character(task$Cell_type)
SEED <- as.integer(task[[seed_col]])
targets <- c(GENE_A, GENE_B)

if (anyNA(c(PAIR_ID, GENE_A, GENE_B, CELL_TYPE, SEED))) {
  stop("Missing task information.")
}

# 04. Paths
input_file <- file.path(EXPR_DIR, paste0(CELL_TYPE, "_expression5000_CPM.rds"))
gene_file <- file.path(EXPR_DIR, paste0(CELL_TYPE, "_expression5000.txt"))

task_dir <- file.path(OUT_ROOT, PAIR_ID, CELL_TYPE, paste0("seed_", SEED))
dir.create(task_dir, recursive = TRUE, showWarnings = FALSE)

result_file <- file.path(task_dir, "paired_KO_result.rds")
distance_file <- file.path(task_dir, "all_gene_distances.csv")
metric_file <- file.path(task_dir, "global_metrics.csv")
status_file <- file.path(task_dir, "status.txt")

if (file.exists(result_file)) {
  cat("Existing result detected. Skipping task:\n", result_file, "\n")
  quit(save = "no", status = 0)
}
if (!file.exists(input_file)) stop("Preprocessed matrix not found: ", input_file)
if (!file.exists(gene_file)) stop("Fixed gene list not found: ", gene_file)

# 05. Runtime information
cat("\n========== PAIRED KO TASK ==========\n")
cat("Task index:", TASK_INDEX, "\n")
cat("Pair:", PAIR_ID, "\n")
cat("Genes:", GENE_A, "+", GENE_B, "\n")
cat("Cell type:", CELL_TYPE, "\n")
cat("Seed:", SEED, "\n")
cat("Cores:", N_CORES, "\n")
cat("Fixed expression-ranked genes:", N_GENES, "\n")
cat("Networks:", N_NET, "\n")
cat("Cells per network:", N_CELLS, "\n")
cat("Manifold dimensions:", MA_DIM, "\n")
cat("Output:", task_dir, "\n")

writeLines(c(
  paste("Pair:", PAIR_ID),
  paste("Gene_A:", GENE_A),
  paste("Gene_B:", GENE_B),
  paste("Cell_type:", CELL_TYPE),
  paste("Seed:", SEED),
  paste("Task_index:", TASK_INDEX),
  paste("Gene_background:", gene_file),
  "Status: RUNNING"
), status_file)

start_time <- Sys.time()

# 06. Read fixed, already CPM-normalized 5,000-gene matrix
cat("\n[1/5] Reading fixed expression-ranked matrix...\n")

genes <- readLines(gene_file, warn = FALSE)
genes <- unique(genes[nzchar(genes)])
if (length(genes) != N_GENES) {
  stop("Expected ", N_GENES, " genes in ", gene_file,
       "; found ", length(genes), ".")
}

norm_counts <- readRDS(input_file)
if (is.null(dim(norm_counts)) ||
    nrow(norm_counts) != N_GENES ||
    ncol(norm_counts) < N_CELLS) {
  stop("Invalid preprocessed matrix dimensions: ",
       paste(dim(norm_counts), collapse = " x "))
}
if (!identical(rownames(norm_counts), genes)) {
  stop("Gene order in normalized matrix does not match fixed gene list.")
}
if (!all(targets %in% genes)) {
  stop("One or both target genes are absent from the fixed gene background.")
}
if (inherits(norm_counts, "sparseMatrix")) {
  if (any(!is.finite(norm_counts@x))) {
    stop("Non-finite values found in sparse normalized matrix.")
  }
} else if (any(!is.finite(norm_counts))) {
  stop("Non-finite values found in normalized matrix.")
}

N_INPUT_CELLS <- ncol(norm_counts)
cat("Matrix dimensions:", paste(dim(norm_counts), collapse = " x "), "\n")
cat("Both KO targets retained:", all(targets %in% genes), "\n")

# 07. Construct one shared WT network for this seed
cat("\n[2/5] Building shared WT network...\n")

set.seed(SEED)
WT_list <- makeNetworks_fun(
  X = norm_counts,
  q = 0.9,
  priorNetwork = NULL,
  nNet = N_NET,
  nCells = N_CELLS,
  scaleScores = TRUE,
  symmetric = FALSE,
  nComp = N_COMP,
  nCores = N_CORES
)
cat("WT networks constructed:", length(WT_list), "\n")
if (length(WT_list) != N_NET) {
  stop("Expected ", N_NET, " WT networks; obtained ", length(WT_list), ".")
}

cat("\nTensor decomposition...\n")
set.seed(SEED)
td_result <- tensor_fun(
  xList = WT_list,
  K = TD_K,
  maxError = TD_MAX_ERROR,
  maxIter = TD_MAX_ITER,
  nDecimal = 3,
  seed = SEED
)

WT <- td_result$X
rm(WT_list, td_result)
gc()

WT <- strictDirection_fun(WT, lambda = 0)
WT <- as.matrix(WT)
diag(WT) <- 0
WT <- t(WT)

cat("WT network dimensions:", paste(dim(WT), collapse = " x "), "\n")
if (nrow(WT) != N_GENES || ncol(WT) != N_GENES) {
  stop("WT network is not 5,000 x 5,000.")
}
if (!all(targets %in% rownames(WT))) stop("Target genes missing from WT network.")

# 08. Paired single and double perturbations from identical WT
run_one_KO <- function(WT, genes, condition) {
  cat("\n----------------------------------\n")
  cat("Condition:", condition, "\n")
  cat("KO genes:", paste(genes, collapse = " + "), "\n")

  # Each KO starts from the same immutable WT reference.
  KO <- WT
  KO[genes, ] <- 0

  MA <- manifold_fun(
    X = WT,
    Y = KO,
    d = MA_DIM,
    nCores = N_CORES
  )

  DR <- dRegulation_fun(
    MA,
    gKO = genes,
    empiricalNull = FALSE,
    direction = NULL
  )
  DR <- as.data.frame(DR)

  if (!all(c("gene", "distance") %in% names(DR))) {
    stop("Unexpected differential regulation output for ", condition,
         "; columns: ", paste(names(DR), collapse = ", "))
  }

  DR$gene <- as.character(DR$gene)
  DR$distance <- as.numeric(DR$distance)
  DR <- DR[!is.na(DR$gene) & is.finite(DR$distance), , drop = FALSE]

  cat("Genes with valid distances:", nrow(DR), "\n")
  list(condition = condition, KO_genes = genes, differential_regulation = DR)
}

cat("\n[3/5] Running paired KO conditions...\n")
res_A <- run_one_KO(WT, GENE_A, "A_KO")
res_B <- run_one_KO(WT, GENE_B, "B_KO")
res_AB <- run_one_KO(WT, targets, "AB_DKO")

# 09. Extract global distances on the common gene set
cat("\n[4/5] Extracting global distances...\n")

distance_list <- list(
  A_KO = res_A$differential_regulation,
  B_KO = res_B$differential_regulation,
  AB_DKO = res_AB$differential_regulation
)

distance_long_raw <- rbindlist(lapply(names(distance_list), function(nm) {
  z <- distance_list[[nm]]
  data.table(gene = z$gene, Condition = nm, distance = z$distance)
}))

distance_wide <- dcast(distance_long_raw, gene ~ Condition, value.var = "distance")
distance_wide <- distance_wide[complete.cases(distance_wide)]
distance_wide <- distance_wide[!gene %in% targets]
stopifnot(nrow(distance_wide) == N_GENES - 2L)

distance_long <- melt(
  distance_wide,
  id.vars = "gene",
  variable.name = "Condition",
  value.name = "distance"
)
fwrite(distance_long, distance_file)

# 10. Global perturbation metrics
calc_metrics <- function(x) {
  x <- x[is.finite(x)]
  q99 <- unname(quantile(x, 0.99))
  data.table(
    N_genes = length(x),
    Mean = mean(x),
    Median = median(x),
    SD = sd(x),
    P90 = unname(quantile(x, 0.90)),
    P95 = unname(quantile(x, 0.95)),
    P99 = q99,
    Total = sum(x),
    Top1_mean = mean(x[x >= q99])
  )
}

metrics <- rbindlist(lapply(c("A_KO", "B_KO", "AB_DKO"), function(nm) {
  cbind(data.table(Condition = nm), calc_metrics(distance_wide[[nm]]))
}))
fwrite(metrics, metric_file)

# 11. Save task results and metadata
elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))

output <- list(
  metadata = list(
    Pair_ID = PAIR_ID,
    Gene_A = GENE_A,
    Gene_B = GENE_B,
    Cell_type = CELL_TYPE,
    Seed = SEED,
    N_cores = N_CORES,
    N_genes = N_GENES,
    Gene_selection = "Eligible targets retained; remaining genes ranked by mean CPM after QC",
    N_input_cells = N_INPUT_CELLS,
    N_networks = N_NET,
    N_cells_per_network = N_CELLS,
    N_components = N_COMP,
    MA_dimensions = MA_DIM,
    elapsed_minutes = elapsed
  ),
  WT_dimensions = dim(WT),
  conditions = list(A_KO = res_A, B_KO = res_B, AB_DKO = res_AB),
  global_distances = distance_long,
  global_metrics = metrics
)

tmp_file <- paste0(result_file, ".tmp")
saveRDS(output, tmp_file)
if (!file.rename(tmp_file, result_file)) stop("Failed to finalize result RDS.")

writeLines(c(
  paste("Pair:", PAIR_ID),
  paste("Cell_type:", CELL_TYPE),
  paste("Seed:", SEED),
  paste("Elapsed_minutes:", round(elapsed, 3)),
  paste("WT_dimensions:", paste(dim(WT), collapse = " x ")),
  paste("N_common_genes:", nrow(distance_wide)),
  paste("N_genes:", N_GENES),
  "Status: SUCCESS"
), status_file)

cat("\n========== TASK COMPLETED ==========\n")
cat("Elapsed minutes:", round(elapsed, 3), "\n")
cat("Common genes:", nrow(distance_wide), "\n")
cat("Result:", result_file, "\n")
print(metrics)

rm(norm_counts, WT, res_A, res_B, res_AB, output)
gc()
