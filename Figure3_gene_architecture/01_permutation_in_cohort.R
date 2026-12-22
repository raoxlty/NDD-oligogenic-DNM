############################################################
# Figure 2: multiple-hit gene architecture
# Primary null: gene labels shuffled WITHIN COHORT only
# Fixed: disorder (ASD/DD analyzed separately), individual hit count, gene frequency within cohort
############################################################

rm(list=ls())
library(readxl); library(dplyr); library(tidyr); library(purrr); library(stringr); library(parallel)
setwd(file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), ""))

############################################################
# 0. SETTINGS
############################################################
# dir.create(outdir,showWarnings=FALSE,recursive=TRUE)

dnm_file <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "01_base_file/20260901_final_DNM_cleaned.xlsx")
sample_file <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "01_base_file/spark_v2_asc_ssc.xlsx")
sfari_file <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "01_base_file/high_confidence_gene_sfari_clinGen.xlsx")
ddg2p_file <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "01_base_file/G2P_DD_2026-09-23.csv")
outdir <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/figure2_latest")
dir.create(outdir,showWarnings=FALSE,recursive=TRUE)

N_PERM <- as.integer(Sys.getenv("N_PERM",unset="100000"))
CHUNK_SIZE <- as.integer(Sys.getenv("CHUNK_SIZE",unset="1000"))
N_CORE <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK",unset="16"))
SEED_ASD <- 20260924L; SEED_DD <- 20260925L
cat("N_PERM =",N_PERM," CHUNK_SIZE =",CHUNK_SIZE," N_CORE =",N_CORE,"\n")

############################################################
# 1. READ + DEFINE LGD/AM
############################################################
dnm <- read_excel(dnm_file); sample_info <- read_excel(sample_file)
dnm <- dnm %>% 
  mutate(id=as.character(id), SNV=nchar(Ref)==1 & nchar(Alt)==1,
         DNV=case_when(
           ExonicFunc.refGene %in% c("stopgain","frameshift substitution","frameshift deletion","frameshift insertion")~"dnLGD", 
           str_detect(Func.refGene,"splicing")~"dnLGD", 
           ExonicFunc.refGene=="nonsynonymous SNV"~"dnMIS", 
           ExonicFunc.refGene=="synonymous SNV"~"dnSYN", 
           TRUE~"other"),
         LGD= DNV=="dnLGD", 
         AM= DNV=="dnMIS" & SNV & AlphaMissense_pred=="P", 
         LGD_AM=LGD|AM)

# ASD roster is the source of cohort/status for ASD
asd_meta <- sample_info %>% mutate(id=as.character(id), 
                                   cohort=case_when(tolower(cohort)%in%c("spark","spark_v2")~"spark_v2",
                                                    toupper(cohort)=="ASC"~"ASC",
                                                    toupper(cohort)=="SSC"~"SSC",
                                                    TRUE~as.character(cohort)), 
                                   Status=case_when(Status%in%c("ASD","Case")~"ASD",
                                                    Status%in%c("Sibling","Sib","Control")~"Sibling",
                                                    TRUE~NA_character_)) %>% filter(Status=="ASD") %>% 
  transmute(id,cohort,disorder="ASD")

# DD status is read from DNM table; accept either status or Status column
status_col <- intersect(c("status","Status"),names(dnm))[1]
if(is.na(status_col)) stop("Cannot find DD status column: expected 'status' or 'Status' in DNM table.")

prepare_edges <- function(x){
  x %>% filter(!is.na(gene),gene!="") %>% 
    mutate(person_key=paste(cohort,id,sep="::")) %>% 
    group_by(person_key) %>% 
    mutate(n_hit=n_distinct(gene),
           hit_group=ifelse(n_hit==1,"1-hit","2+ hit")) %>% 
    ungroup()}

asd_edges <- dnm %>% transmute(id,gene=toupper(Gene.refGene),LGD,AM,LGD_AM) %>% 
  inner_join(asd_meta,by="id") %>% 
  filter(LGD_AM) %>% 
  transmute(id,cohort,disorder,gene,variant_class=ifelse(LGD,"LGD","AM")) %>% 
  prepare_edges()

dd_edges <- dnm %>% 
  mutate(.status=as.character(.data[[status_col]])) %>% 
  filter(.status=="DD",LGD_AM) %>% 
  transmute(id=as.character(id),
            cohort=as.character(cohort),
            disorder="DD",
            gene=toupper(Gene.refGene),
            variant_class=ifelse(LGD,"LGD","AM")) %>% 
  prepare_edges()

stopifnot(!anyDuplicated(paste(asd_edges$person_key,asd_edges$gene,sep="|")))
stopifnot(!anyDuplicated(paste(dd_edges$person_key,dd_edges$gene,sep="|")))

write.csv(asd_edges,file.path(outdir,"01_ASD_edges.csv"),row.names=FALSE)
write.csv(dd_edges,file.path(outdir,"02_DD_edges.csv"),row.names=FALSE)


############################################################
# DESCRIPTIVE: exactly-2-hit architecture
# 1-hit vs 2+ consensus proportion: descriptive basis for main panel A
describe_edge_consensus <- function(edges,gene_set,label){
  edges %>% mutate(consensus=gene %in% gene_set) %>% 
    group_by(hit_group) %>% 
    summarise(n=n(),
              n_consensus=sum(consensus),
              prop_consensus=mean(consensus),
              .groups="drop") %>% 
    mutate(analysis=label) }

write.csv(describe_edge_consensus(asd_edges,asd_consensus,"ASD consensus"),
          file.path(outdir,"20_ASD_1hit_2plus_consensus_descriptive.csv"),row.names=FALSE)

write.csv(describe_edge_consensus(dd_edges,dd_consensus,"DD consensus"),
          file.path(outdir,"21_DD_1hit_2plus_consensus_descriptive.csv"),row.names=FALSE)

############################################################
# PERMUTATION BANK: shuffle GENE only within COHORT
# Important: ASD and DD are analyzed separately, so disorder/status is automatically fixed.
# Fixed by design: each person's number of hit slots; each gene's count within each cohort.
# variant_class is NOT used in the permutation and this bank is intended for gene-level analyses.
############################################################
build_gene_perm_bank <- function(edges,bank_dir,prefix,nperm=N_PERM,chunk_size=CHUNK_SIZE,seed=1L,ncore=N_CORE,max_try=500L,compress="gzip"){
  dir.create(bank_dir,showWarnings=FALSE,recursive=TRUE)
  gene_symbols <- sort(unique(edges$gene)); gene_map <- tibble(gene_code=seq_along(gene_symbols),gene_symbol=gene_symbols); gene0 <- match(edges$gene,gene_symbols)
  person_code <- as.integer(factor(edges$person_key)); n_gene <- length(gene_symbols); strata_idx <- split(seq_len(nrow(edges)),edges$cohort)
  perm_one <- function(){
    for(k in seq_len(max_try)){
      gp <- gene0
      for(idx in strata_idx) gp[idx] <- sample(gene0[idx],length(idx),replace=FALSE)
      key <- as.double(person_code)*(n_gene+1)+gp
      if(anyDuplicated(key)==0) return(gp)
    }
    stop(prefix,": permutation failed after max_try attempts")
  }
  metadata <- list(prefix=prefix,null_model="Gene labels shuffled within cohort; disorder analyzed separately; individual hit count and within-cohort gene frequency fixed; variant_class not used.",nperm=nperm,chunk_size=chunk_size,seed=seed,n_edges=nrow(edges),gene_map=gene_map,edge_table=edges %>% select(person_key,id,cohort,disorder,gene,variant_class,n_hit,hit_group),original_gene_code=gene0)
  meta_file <- file.path(bank_dir,paste0(prefix,"_metadata.rds"))
  if(file.exists(meta_file)){
    oldmeta <- readRDS(meta_file)
    if(!identical(oldmeta$edge_table,metadata$edge_table)) stop(prefix,": existing permutation bank was built from a different edge table")
    if(!identical(oldmeta$chunk_size,chunk_size) || !identical(oldmeta$seed,seed)) stop(prefix,": existing bank uses a different CHUNK_SIZE or seed; use a new bank directory")
  }
  saveRDS(metadata,meta_file,compress="gzip")
  write.csv(gene_map,file.path(bank_dir,paste0(prefix,"_gene_code_map.csv")),row.names=FALSE)
  nchunk <- ceiling(nperm/chunk_size); chunk_ids <- seq_len(nchunk)
  run_chunk <- function(ch){
    start <- (ch-1L)*chunk_size+1L; end <- min(ch*chunk_size,nperm); n_this <- end-start+1L
    outfile <- file.path(bank_dir,sprintf("%s_perm_%06d_%06d.rds",prefix,start,end))
    if(file.exists(outfile)) return(tibble(chunk=ch,start=start,end=end,status="exists"))
    set.seed(seed+ch-1L); M <- matrix(NA_integer_,nrow=n_this,ncol=nrow(edges))
    for(i in seq_len(n_this)) M[i,] <- perm_one()
    saveRDS(M,outfile,compress=compress); rm(M); gc(FALSE)
    tibble(chunk=ch,start=start,end=end,status="written")
  }
  t0 <- Sys.time(); cat(prefix,": generating",nperm,"permutations in",nchunk,"chunks; cores =",ncore,"\n")
  status <- if(.Platform$OS.type=="unix" && ncore>1) bind_rows(mclapply(chunk_ids,run_chunk,mc.cores=ncore,mc.preschedule=FALSE)) else bind_rows(lapply(chunk_ids,run_chunk))
  elapsed <- as.numeric(difftime(Sys.time(),t0,units="mins")); write.csv(status,file.path(bank_dir,paste0(prefix,"_bank_status.csv")),row.names=FALSE); writeLines(paste("elapsed_minutes",elapsed),file.path(bank_dir,paste0(prefix,"_runtime.txt")))
  cat(prefix,": bank finished in",round(elapsed,2),"min\n"); invisible(status)
}

bank_root <- file.path(outdir,"30_permutation_bank_cohort_fixed"); asd_bank <- file.path(bank_root,"ASD"); dd_bank <- file.path(bank_root,"DD")
build_gene_perm_bank(asd_edges,asd_bank,"ASD",seed=SEED_ASD); build_gene_perm_bank(dd_edges,dd_bank,"DD",seed=SEED_DD)


############################################################
# SESSION INFO
############################################################
writeLines(capture.output(sessionInfo()),file.path(outdir,"99_sessionInfo.txt"))
cat("Done. Output:",outdir,"\n")
