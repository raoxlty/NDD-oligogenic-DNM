
#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(parallel)})

# ===== 0. Parameters =====
ROOT <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/03_new_gene_pair")
BASE <- file.path(ROOT,"07_mutability_permutation")
OUT <- file.path(BASE,"02_permutation")
MODE <- Sys.getenv("MODE","prepare")
N_PERM <- as.integer(Sys.getenv("N_PERM","100000"))
CHUNK <- as.integer(Sys.getenv("CHUNK_SIZE","1000"))
CORES <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK","4"))
TASK <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID","1"))
SEED <- 20261020L
GROUPS <- c("ASD","DD","Sib")
stopifnot(N_PERM>=1,CHUNK>=1,CORES>=1,N_PERM<1000000L)
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
setDTthreads(1)

BG <- file.path(BASE,"01_mutation_rates","03_gene_sampling_probabilities.tsv")
EDGES <- file.path(ROOT,"01_data_qc","01_patient_gene_edges.csv")
PAT <- file.path(OUT,"04_multihit_patients.tsv")
SNAP <- file.path(OUT,"04_sampling_background.rds")
META <- file.path(OUT,"04_input_manifest.rds")

# ===== 1. Functions =====
getfile <- function(gr,s,e) file.path(OUT,gr,sprintf("perm_%05d_%05d.rds",s,e))

load_input <- function() {
  stopifnot(file.exists(PAT),file.exists(SNAP),file.exists(META))
  m <- readRDS(META)
  stopifnot(identical(unname(tools::md5sum(c(PAT,SNAP))),m$md5))
  stopifnot(CHUNK==m$chunk,SEED==m$seed)
  list(p=fread(PAT),bg=readRDS(SNAP))
}

valid <- function(f,gr,ids,p,genes) {
  if(!file.exists(f)) return(FALSE)
  z <- tryCatch(readRDS(f),error=function(e) NULL)
  if(is.null(z) || !is.data.table(z)) return(FALSE)
  if(!all(c("group","person_key","gene","perm") %in% names(z))) return(FALSE)
  if(nrow(z)!=sum(p$n_hit)*length(ids) || anyNA(z)) return(FALSE)
  if(any(z$group!=gr) || any(!z$gene %in% genes)) return(FALSE)
  if(!identical(sort(unique(z$perm)),as.integer(ids))) return(FALSE)
  ck <- z[,.(n=.N,u=uniqueN(gene)),by=.(perm,person_key)]
  if(nrow(ck)!=nrow(p)*length(ids)) return(FALSE)
  ck <- merge(ck,p[,.(person_key,n_hit)],by="person_key",all.x=TRUE)
  !anyNA(ck$n_hit) && all(ck$n==ck$n_hit & ck$u==ck$n_hit)
}

# ===== 2. Prepare =====
if(MODE=="prepare") {
  bg <- fread(BG)
  bg[,gene:=toupper(trimws(gene))]
  stopifnot(!anyNA(bg$gene),all(nzchar(bg$gene)),!anyDuplicated(bg$gene),
            all(is.finite(bg$sampling_prob)),all(bg$sampling_prob>0),
            abs(sum(bg$sampling_prob)-1)<1e-8)

  edges <- fread(EDGES,select=c("group","person_key","gene"))
  edges[,gene:=toupper(trimws(gene))]
  edges <- unique(edges[group %in% GROUPS & !is.na(person_key) & !is.na(gene) & nzchar(gene)])

  before <- edges[,.(n_hit_before=.N),by=.(group,person_key)]
  matched <- edges[gene %in% bg$gene]
  after <- matched[,.(n_hit_after=.N),by=.(group,person_key)]
  comparison <- merge(before,after,by=c("group","person_key"),all.x=TRUE)
  comparison[is.na(n_hit_after),n_hit_after:=0L]
  comparison[,`:=`(multihit_before=n_hit_before>=2,multihit_after=n_hit_after>=2)]

  qc <- comparison[,.(n_patients=.N,n_multihit_before=sum(multihit_before),
    n_multihit_after=sum(multihit_after),
    n_lost_multihit=sum(multihit_before & !multihit_after),
    n_edges_removed=sum(n_hit_before-n_hit_after)),by=group]
  setorder(qc,group)

  patients <- comparison[n_hit_after>=2,.(group,person_key,n_hit=n_hit_after)]
  setorder(patients,group,person_key)
  stopifnot(nrow(patients)>0,max(patients$n_hit)<=nrow(bg))
  stopifnot(all(GROUPS %in% patients$group))
  obs <- merge(matched,patients[,.(group,person_key)],by=c("group","person_key"))

  existing <- unlist(lapply(GROUPS,function(g)
    list.files(file.path(OUT,g),pattern="^perm_[0-9]+_[0-9]+\\.rds$",full.names=TRUE)))
  if(length(existing)>0) {
    if(!file.exists(META) || !file.exists(SNAP) || !file.exists(PAT))
      stop("Existing permutations without input manifest.")
    old <- readRDS(META)
    if(old$chunk!=CHUNK || old$seed!=SEED ||
       !identical(readRDS(SNAP),bg[,.(gene,sampling_prob)]) ||
       !isTRUE(all.equal(fread(PAT),patients,check.attributes=FALSE)))
      stop("Inputs changed. Use a new output directory.")
  }

  fwrite(comparison,file.path(OUT,"04_patient_filter_qc.tsv"),sep="\t")
  fwrite(qc,file.path(OUT,"04_filter_summary.tsv"),sep="\t")
  fwrite(patients,PAT,sep="\t")
  fwrite(obs,file.path(OUT,"04_observed_multihit_edges.tsv"),sep="\t")
  saveRDS(bg[,.(gene,sampling_prob)],SNAP)
  saveRDS(list(chunk=CHUNK,seed=SEED,
    md5=unname(tools::md5sum(c(PAT,SNAP)))),META)
  print(qc)
  cat("Prepared:",nrow(patients),"multi-hit patients\n")
  quit(save="no")
}

# ===== 3. Parallel permutation =====
if(MODE=="permute") {
  x <- load_input()
  p_all <- x$p
  genes <- x$bg$gene
  prob <- x$bg$sampling_prob

  n_chunks <- ceiling(N_PERM/CHUNK)
  stopifnot(TASK>=1,TASK<=length(GROUPS)*n_chunks)
  gi <- (TASK-1L)%/%n_chunks+1L
  ci <- (TASK-1L)%%n_chunks+1L
  gr <- GROUPS[gi]
  s <- (ci-1L)*CHUNK+1L
  e <- min(ci*CHUNK,N_PERM)
  ids <- seq.int(s,e)

  p <- p_all[group==gr]
  stopifnot(nrow(p)>0,max(p$n_hit)<=length(genes))
  dir.create(file.path(OUT,gr),recursive=TRUE,showWarnings=FALSE)
  outfile <- getfile(gr,s,e)

  if(valid(outfile,gr,ids,p,genes)) {
    cat("SKIP:",gr,s,e,"\n")
    quit(save="no")
  }

  
  # ===== Fast weighted sampling =====
  person <- p$person_key
  nhit <- p$n_hit
  np <- length(nhit)
  total <- sum(nhit)
  maxhit <- max(nhit)
  cumprob <- cumsum(prob)/sum(prob)
  cumprob[length(cumprob)] <- 1

  # Positions corresponding to each patient's hit slots
  slot_idx <- rep(seq_len(np),nhit)+(sequence(nhit)-1L)*np
  person_slots <- rep(person,nhit)
  active <- lapply(seq_len(maxhit),function(k) which(nhit>=k))

  run_one <- function(b) {
    set.seed(as.integer(SEED+gi*1000000+b))
    g <- matrix(NA_integer_,nrow=np,ncol=maxhit)

    for(k in seq_len(maxhit)) {
      idx <- active[[k]]
      draw <- findInterval(runif(length(idx)),cumprob)+1L

      if(k>1L) {
        bad <- rep(FALSE,length(idx))
        for(j in seq_len(k-1L)) bad <- bad | draw==g[idx,j]

        while(any(bad)) {
          pos <- which(bad)
          draw[pos] <- findInterval(runif(length(pos)),cumprob)+1L
          bad[] <- FALSE
          for(j in seq_len(k-1L)) bad <- bad | draw==g[idx,j]
        }
      }
      g[idx,k] <- draw
    }
    g[slot_idx]
  }

  cat("START:",gr,s,e,"Patients:",np,"Cores:",CORES,"\n")
  t0 <- Sys.time()

  M <- matrix(unlist(mclapply(ids,run_one,
    mc.cores=min(CORES,length(ids)),mc.set.seed=FALSE),
    use.names=FALSE),ncol=length(ids))

  res <- data.table(group=gr,
    person_key=rep(person_slots,length(ids)),
    gene=genes[as.vector(M)],
    perm=rep(ids,each=total))

  cat("Sampling elapsed:",
      round(as.numeric(difftime(Sys.time(),t0,units="secs")),2),"sec\n")

  
  tmp <- paste0(outfile,".tmp_",Sys.getpid())
  saveRDS(res,tmp,compress="gzip")
  if(!file.rename(tmp,outfile)) stop("Failed to save: ",outfile)
  stopifnot(valid(outfile,gr,ids,p,genes))
  cat("DONE:",gr,s,e,"Rows:",nrow(res),"\n")
  quit(save="no")
}

# ===== 4. Final QC =====
if(MODE=="check") {
  x <- load_input()
  result <- list()

  for(gr in GROUPS) {
    p <- x$p[group==gr]
    for(s in seq.int(1L,N_PERM,by=CHUNK)) {
      e <- min(s+CHUNK-1L,N_PERM)
      ok <- valid(getfile(gr,s,e),gr,seq.int(s,e),p,x$bg$gene)
      result[[length(result)+1L]] <- data.table(
        group=gr,start=s,end=e,status=if(ok) "OK" else "FAIL")
    }
  }

  check <- rbindlist(result)
  fwrite(check,file.path(OUT,"04_chunk_check.tsv"),sep="\t")
  print(check[,.(n_chunks=.N,n_ok=sum(status=="OK"),
                n_fail=sum(status=="FAIL")),by=group])

  if(any(check$status=="FAIL")) stop("Incomplete or invalid permutations.")

  qc <- x$p[,.(n_patients=.N,n_hits=sum(n_hit)),by=group]
  qc[,`:=`(n_permutations=N_PERM,n_background_genes=nrow(x$bg))]
  fwrite(qc,file.path(OUT,"04_permutation_qc.tsv"),sep="\t")
  cat("All permutations validated.\n")
  quit(save="no")
}

stop("Unknown MODE: ",MODE)
