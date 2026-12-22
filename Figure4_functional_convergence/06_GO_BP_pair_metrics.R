
#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(Matrix)})

# ===== 0. Parameters =====
ROOT <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "05_multihit_architecture/03_new_gene_pair")
BASE <- file.path(ROOT,"07_mutability_permutation")
PERM <- file.path(BASE,"02_permutation")
OUT <- file.path(BASE,"04_pair_metrics","GO_BP_cosine")
REF <- file.path(BASE,"03_pair_reference","GO_BP","01_GO_BP_reference.rds")
MODE <- Sys.getenv("MODE","observed")
N_PERM <- as.integer(Sys.getenv("N_PERM","100000"))
CHUNK <- as.integer(Sys.getenv("CHUNK_SIZE","1000"))
BATCH <- as.integer(Sys.getenv("METRIC_BATCH","25"))
PAIR_BATCH <- as.integer(Sys.getenv("PAIR_BATCH","10000"))
TASK <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID","1"))
GROUPS <- c("ASD","DD","Sib")
stopifnot(BATCH>0,PAIR_BATCH>0,CHUNK>0,N_PERM>0)
setDTthreads(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK","2")))
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)

# ===== 1. Reference =====
ref <- readRDS(REF)
W <- ref$matrix
stopifnot(inherits(W,"sparseMatrix"),nrow(W)==length(ref$genes),
          length(ref$annotated)==nrow(W),!anyDuplicated(ref$genes))
gene_id <- setNames(seq_along(ref$genes),ref$genes)
annotated <- as.logical(ref$annotated)
rm(ref);gc(FALSE)

patients <- fread(file.path(PERM,"04_multihit_patients.tsv"))
stopifnot(all(c("group","person_key","n_hit") %in% names(patients)))

# ===== 2. Pair positions within each patient =====
make_index <- function(p) {
  starts <- cumsum(c(1L,head(p$n_hit,-1L)))
  z <- lapply(seq_len(nrow(p)),function(i) {
    ix <- seq.int(starts[i],length.out=p$n_hit[i])
    ij <- combn(ix,2L)
    data.table(pid=i,i1=ij[1,],i2=ij[2,])
  })
  rbindlist(z)
}

# ===== 3. Vectorized sparse GO cosine =====
score_pairs <- function(a,b) {
  valid <- annotated[a] & annotated[b]
  ans <- rep(NA_real_,length(a))
  pos <- which(valid)
  if(length(pos)) {
    for(s in seq.int(1L,length(pos),by=PAIR_BATCH)) {
      ix <- pos[seq.int(s,min(s+PAIR_BATCH-1L,length(pos)))]
      ans[ix] <- Matrix::rowSums(W[a[ix],,drop=FALSE] * W[b[ix],,drop=FALSE])
    }
  }
  # Only numerical rounding correction; missing annotations remain NA.
  ans[is.finite(ans)] <- pmax(0,pmin(1,ans[is.finite(ans)]))
  ans
}

# ===== 4. Compute one permutation batch =====
calculate <- function(x,p,idx) {
  setorder(x,perm,person_key)
  ids <- sort(unique(x$perm))
  nh <- sum(p$n_hit)
  slots <- rep(as.character(p$person_key),p$n_hit)
  stopifnot(nrow(x)==nh*length(ids),
            identical(as.character(x$person_key),rep(slots,length(ids))),
            identical(x$perm,rep(ids,each=nh)))

  g <- unname(gene_id[x$gene])
  if(anyNA(g)) stop("Unknown background gene")
  gm <- matrix(g,nrow=nh,ncol=length(ids))
  a <- as.vector(gm[idx$i1,,drop=FALSE])
  b <- as.vector(gm[idx$i2,,drop=FALSE])
  score <- score_pairs(a,b)

  z <- data.table(perm=rep(ids,each=nrow(idx)),
                  pid=rep(idx$pid,length(ids)),
                  score=score)

  # Patient-weighted: average pairs per patient, then average patients.
  pm <- z[,.(patient_mean=if(all(is.na(score))) NA_real_
            else mean(score,na.rm=TRUE),
            n_valid=sum(is.finite(score))),by=.(perm,pid)]

  pw <- pm[,.(patient_mean_GO=mean(patient_mean,na.rm=TRUE),
               n_valid_patients=sum(n_valid>0)),by=perm]

  # Pair-weighted: pool all evaluable pairs.
  qw <- z[,.(n_pairs=.N,
              n_valid_pairs=sum(is.finite(score)),
              pair_mean_GO=mean(score,na.rm=TRUE),
              n_positive_pairs=sum(score>0,na.rm=TRUE)),
          by=perm]

  ans <- merge(pw,qw,by="perm")
  ans[,`:=`(n_patients=nrow(p),
            patient_coverage=n_valid_patients/nrow(p),
            pair_coverage=n_valid_pairs/n_pairs,
            positive_pair_fraction=n_positive_pairs/n_valid_pairs)]
  for(nm in names(ans)) if(is.numeric(ans[[nm]]))
    set(ans,which(is.nan(ans[[nm]])),nm,NA_real_)
  ans
}

# ===== 5. Observed data =====
if(MODE=="observed") {
  obs <- fread(file.path(PERM,"04_observed_multihit_edges.tsv"))
  results <- list()

  for(gr in GROUPS) {
    p <- copy(patients[group==gr]);setorder(p,person_key)
    idx <- make_index(p)
    x <- obs[group==gr,.(person_key,gene)]
    x[,perm:=0L]
    z <- calculate(x,p,idx)
    z[,group:=gr]
    results[[gr]] <- z
    cat("Observed:",gr,"pairs:",z$n_pairs,
        "coverage:",round(z$pair_coverage,4),
        "patient_mean:",round(z$patient_mean_GO,5),"\n")
  }

  ans <- rbindlist(results)
  setcolorder(ans,c("group",setdiff(names(ans),"group")))
  fwrite(ans,file.path(OUT,"01_observed_GO_BP_cosine.tsv"),sep="\t")
  quit(save="no")
}

# ===== 6. Permutation chunks =====
if(MODE=="permute") {
  nchunk <- ceiling(N_PERM/CHUNK)
  stopifnot(TASK>=1,TASK<=length(GROUPS)*nchunk)
  gi <- (TASK-1L)%/%nchunk+1L
  ci <- (TASK-1L)%%nchunk+1L
  gr <- GROUPS[gi]
  s <- (ci-1L)*CHUNK+1L
  e <- min(ci*CHUNK,N_PERM)

  dir.create(file.path(OUT,gr),recursive=TRUE,showWarnings=FALSE)
  outfile <- file.path(OUT,gr,sprintf("GO_%05d_%05d.tsv",s,e))

  if(file.exists(outfile)) {
    old <- tryCatch(fread(outfile),error=function(e) NULL)
    if(!is.null(old) && nrow(old)==e-s+1L &&
       all(c("patient_mean_GO","pair_mean_GO","pair_coverage") %in% names(old)) &&
       identical(old$perm,seq.int(s,e)) && all(old$group==gr)) {
      cat("SKIP:",gr,s,e,"\n")
      quit(save="no")
    }
  }

  t0 <- Sys.time()
  p <- copy(patients[group==gr]);setorder(p,person_key)
  idx <- make_index(p)
  infile <- file.path(PERM,gr,sprintf("perm_%05d_%05d.rds",s,e))
  x <- as.data.table(readRDS(infile))
  stopifnot(nrow(x)==sum(p$n_hit)*(e-s+1L),
            identical(sort(unique(x$perm)),seq.int(s,e)))

  results <- list()
  for(k in seq.int(s,e,by=BATCH)) {
    last <- min(k+BATCH-1L,e)
    results[[length(results)+1L]] <- calculate(
      x[perm>=k & perm<=last],p,idx)
  }

  ans <- rbindlist(results)
  stopifnot(nrow(ans)==e-s+1L,identical(ans$perm,seq.int(s,e)))
  ans[,group:=gr]
  setcolorder(ans,c("group",setdiff(names(ans),"group")))

  tmp <- paste0(outfile,".tmp_",Sys.getpid())
  fwrite(ans,tmp,sep="\t")
  stopifnot(file.rename(tmp,outfile))
  cat("DONE:",gr,s,e,"pairs/perm:",nrow(idx),
      "elapsed_sec:",
      round(as.numeric(difftime(Sys.time(),t0,units="secs")),1),"\n")
  quit(save="no")
}

# ===== 7. Full permutation statistics =====
if(MODE=="summary") {
  obs <- fread(file.path(OUT,"01_observed_GO_BP_cosine.tsv"))
  metrics <- c("patient_mean_GO","pair_mean_GO","positive_pair_fraction")
  results <- list(); qc <- list()

  for(gr in GROUPS) {
    files <- sort(list.files(file.path(OUT,gr),
      pattern="^GO_[0-9]+_[0-9]+\\.tsv$",full.names=TRUE))
    if(length(files)!=ceiling(N_PERM/CHUNK))
      stop(gr,": incomplete permutation files")

    x <- rbindlist(lapply(files,fread))
    setorder(x,perm)
    stopifnot(nrow(x)==N_PERM,identical(x$perm,seq_len(N_PERM)),
              all(x$group==gr))
    o <- obs[group==gr]

    for(metric in metrics) {
      v <- x[[metric]]
      observed <- o[[metric]]
      if(length(observed)!=1L || !is.finite(observed) ||
         any(!is.finite(v))) stop("Invalid metric: ",gr," ",metric)

      mu <- mean(v); sdv <- sd(v)
      results[[length(results)+1L]] <- data.table(
        group=gr,metric=metric,n_perm=N_PERM,
        observed=observed,expected=mu,difference=observed-mu,
        OE=if(mu>0) observed/mu else NA_real_,
        Z=if(sdv>0) (observed-mu)/sdv else NA_real_,
        P_greater=(1+sum(v>=observed))/(N_PERM+1),
        P_less=(1+sum(v<=observed))/(N_PERM+1),
        P_two=(1+sum(abs(v-mu)>=abs(observed-mu)))/(N_PERM+1))
    }

    qc[[gr]] <- data.table(
      group=gr,n_pairs=o$n_pairs,
      observed_pair_coverage=o$pair_coverage,
      perm_pair_coverage_mean=mean(x$pair_coverage),
      observed_patient_coverage=o$patient_coverage,
      perm_patient_coverage_mean=mean(x$patient_coverage))
    cat("SUMMARY DONE:",gr,"\n")
  }

  z <- rbindlist(results)
  z[,FDR_BH:=p.adjust(P_two,method="BH")]
  fwrite(z,file.path(OUT,"02_GO_BP_cosine_statistics.tsv"),sep="\t")
  fwrite(rbindlist(qc),file.path(OUT,"03_GO_BP_cosine_coverage.tsv"),sep="\t")
  print(z)
  quit(save="no")
}

stop("Unknown MODE: ",MODE)
