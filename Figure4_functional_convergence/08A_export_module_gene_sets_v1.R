
#!/usr/bin/env Rscript

rm(list=ls())
suppressPackageStartupMessages(library(data.table))

############################################################
# 0. Paths
############################################################

BASE <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/03_new_gene_pair/07_mutability_permutation")

INPUT <- file.path(BASE,"05_module_analysis/02_integrated_M01_M07_energy_v1/01_M01_M07_background_master.tsv")
OUT <- file.path(BASE,"05_module_analysis/04_module_gene_sets_energy_v1")

dir.create(OUT,recursive=TRUE,showWarnings=FALSE)

############################################################
# 1. Read integrated module membership
############################################################

stopifnot(file.exists(INPUT))
master <- fread(INPUT)

mods <- sprintf("M%02d",1:7)

stopifnot(
  all(c("gene_id","gene",mods) %in% names(master)),
  !anyNA(master$gene),
  !anyDuplicated(master$gene),
  !anyDuplicated(master$gene_id),
  nrow(master)==19476L
)

for(m in mods){
  if(anyNA(master[[m]]) || any(!master[[m]] %in% 0:1)){
    stop("Invalid module membership: ",m)
  }
}

stopifnot(sum(master$M07)==463L)
cat("Background genes:",nrow(master),"; M07 energy genes:",sum(master$M07),"\n")

############################################################
# 2. Extract unique genes for each module
############################################################

module_names <- c(
  M01="SynGO synaptic genes",
  M02="EpiFactors chromatin/epigenetic regulators",
  M03="HumanTF transcription factors",
  M04="Neurodevelopment",
  M05="Cytoskeleton and intracellular trafficking",
  M06="Proteostasis network",
  M07="Generation of precursor metabolites and energy (GO:0006091)"
)

module_genes <- setNames(
  lapply(mods,function(m){
    sort(unique(master[master[[m]]==1L,gene]))
  }),
  mods
)

############################################################
# 3. Long-format gene table and module sizes
############################################################

module_gene_table <- rbindlist(lapply(mods,function(m){
  data.table(
    module=m,
    module_name=unname(module_names[m]),
    gene=module_genes[[m]]
  )
}))

module_gene_table <- merge(
  module_gene_table,
  unique(master[,.(gene_id,gene)]),
  by="gene",
  all.x=TRUE,
  sort=FALSE
)

setcolorder(
  module_gene_table,
  c("module","module_name","gene","gene_id")
)
setorder(module_gene_table,module,gene)

module_sizes <- data.table(
  module=mods,
  module_name=unname(module_names[mods]),
  n_genes=vapply(module_genes,length,integer(1))
)

############################################################
# 4. Module overlaps
############################################################

master[,n_modules:=rowSums(.SD),.SDcols=mods]

overlap_genes <- master[
  n_modules>1,
  c("gene_id","gene","n_modules",mods),
  with=FALSE
]

setorder(overlap_genes,-n_modules,gene)

overlap_summary <- CJ(
  module1=mods,
  module2=mods
)[
  ,
  `:=`(
    n_intersection=mapply(
      function(a,b){
        sum(master[[a]]==1L & master[[b]]==1L)
      },
      module1,module2
    )
  )
]

############################################################
# 5. Save results
############################################################

# Main RDS: directly reusable gene sets
saveRDS(
  list(
    module_genes=module_genes,
    module_names=module_names,
    module_sizes=module_sizes,
    module_gene_table=module_gene_table,
    overlap_genes=overlap_genes,
    overlap_summary=overlap_summary,
    background_genes=master$gene,
    background_master=master,
    source_file=INPUT
  ),
  file.path(OUT,"M01_M07_module_gene_sets.rds"),
  compress="xz"
)

# Individual tables for convenient inspection
fwrite(
  module_gene_table,
  file.path(OUT,"01_all_module_genes.tsv"),
  sep="\t"
)

fwrite(
  module_sizes,
  file.path(OUT,"02_module_sizes.tsv"),
  sep="\t"
)

fwrite(
  overlap_genes,
  file.path(OUT,"03_genes_in_multiple_modules.tsv"),
  sep="\t"
)

fwrite(
  overlap_summary,
  file.path(OUT,"04_module_overlap_counts.tsv"),
  sep="\t"
)

for(m in mods){
  fwrite(
    data.table(gene=module_genes[[m]]),
    file.path(OUT,paste0(m,"_genes.tsv")),
    sep="\t"
  )
}

############################################################
# 6. QC
############################################################

cat("\n========== Module sizes ==========\n")
print(module_sizes)

cat("\nGenes in at least one module:",
    uniqueN(module_gene_table$gene),"\n")

cat("Total module memberships:",
    nrow(module_gene_table),"\n")

cat("Genes belonging to multiple modules:",
    nrow(overlap_genes),"\n")

cat("\nSaved RDS:\n",
    file.path(OUT,"M01_M07_module_gene_sets.rds"),"\n")
cat("Done.\n")

