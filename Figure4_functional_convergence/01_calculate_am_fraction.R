
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})

ROOT <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "")
BASE <- file.path(ROOT, "01_base_file")
OUT  <- file.path(ROOT, "05_multihit_architecture",
                 "03_new_gene_pair", "07_mutability_permutation", "00_data")
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)

# 1. Read all QC-passed DNM events
d <- as.data.table(read_excel(
  file.path(BASE, "20260901_final_DNM_cleaned.xlsx")))
s <- as.data.table(read_excel(
  file.path(BASE, "spark_v2_asc_ssc.xlsx")))

stopifnot(all(c("id","cohort","DNV","Ref","Alt",
                "AlphaMissense_pred") %in% names(d)))
stopifnot(all(c("id","cohort","Status") %in% names(s)))

# 2. Normalize cohort and sample IDs
norm_cohort <- function(x) {
  x <- trimws(as.character(x))
  x[tolower(x) %in% c("spark","spark_v2")] <- "spark_v2"
  x[toupper(x)=="ASC"] <- "ASC"
  x[toupper(x)=="SSC"] <- "SSC"
  x
}

d[, `:=`(id=trimws(as.character(id)),
          cohort=norm_cohort(cohort))]
s[, `:=`(id=trimws(as.character(id)),
          cohort=norm_cohort(cohort),
          Status=trimws(as.character(Status)))]

s[, group := fifelse(
  tolower(Status) %in% c("sibling","sib","control"),
  "Sib",
  fifelse(tolower(Status) %in% c("asd","case"),"ASD",NA_character_)
)]

s <- unique(s[!is.na(group),.(id,cohort,group)])
stopifnot(!s[,any(uniqueN(group)>1),by=.(id,cohort)]$V1)

# 3. Assign ASD/Sib status
d <- merge(d, s, by=c("id","cohort"), all=FALSE)

# 4. Count all missense SNV events
d <- d[DNV=="dnMIS" &
       !is.na(Ref) & !is.na(Alt) &
       nchar(Ref)==1 & nchar(Alt)==1]

d[, AM_P := !is.na(AlphaMissense_pred) &
             AlphaMissense_pred=="P"]

# 5. Overall and cohort-specific fractions
overall <- d[,.(n_all_mis=.N,
                n_am_p=sum(AM_P),
                n_am_missing=sum(is.na(AlphaMissense_pred))),
             by=group]
overall[,am_p_fraction:=n_am_p/n_all_mis]

by_cohort <- d[,.(n_all_mis=.N,
                  n_am_p=sum(AM_P),
                  n_am_missing=sum(is.na(AlphaMissense_pred))),
               by=.(group,cohort)]
by_cohort[,am_p_fraction:=n_am_p/n_all_mis]

# 6. Save
fwrite(overall,file.path(OUT,"02_am_fraction_overall.tsv"),sep="\t")
fwrite(by_cohort,file.path(OUT,"02_am_fraction_by_cohort.tsv"),sep="\t")

print(overall)
print(by_cohort)

# Main fraction: unaffected siblings
f <- overall[group=="Sib",am_p_fraction]
stopifnot(length(f)==1L,is.finite(f),f>0,f<1)
cat("\nMain AM-P fraction (Sib):",f,"\n")

