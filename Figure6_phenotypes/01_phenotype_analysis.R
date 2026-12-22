############################################################
# SPARK V2 phenotype analysis
# Continuous DNM burden: LGD+AM / LGD / AM / SYN
# Main phenotypes + supplementary subscales
############################################################

rm(list=ls())
library(openxlsx)
library(dplyr)
library(tibble)
library(purrr)
library(lmtest)
library(sandwich)
library(ordinal)
library(survival)

############################################################
# 1. Paths and data
############################################################

root <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "06_phenotype_spark_v2")
master_file <- file.path(root,"01_SPARK_V2_phenotype_master.xlsx")
outdir <- file.path(root,"02_continuous_variant_class")
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)

dat <- openxlsx::read.xlsx(master_file) %>% dplyr::mutate(sex=factor(sex),batch=factor(batch))
pcs <- paste0("PC",1:20)

cat("ASD N =",nrow(dat),"\n")
cat("PC20 available =",sum(complete.cases(dat[,pcs])),"\n")

############################################################
# 2. Genetic exposures
############################################################

exposures <- c("n_LGD_AM"="LGD+AM","n_LGD"="LGD","n_AM"="AM","n_SYN"="SYN")
if(!"n_LGD_AM" %in% names(dat) && "n_gene_LGD_AM" %in% names(dat)) exposures <- c("n_gene_LGD_AM"="LGD+AM","n_gene_LGD"="LGD","n_gene_AM"="AM","n_gene_SYN"="SYN")
stopifnot(all(names(exposures) %in% names(dat)))

############################################################
# 3. Phenotypes
############################################################

# Main continuous phenotypes
main_cont <- c(
  fsiq_score="fsiq_age_m",
  dcdq_total="dcdq_age_m",
  vineland_abc="vineland_age_m",
  rbsr_total="rbsr_age_m",
  scq_total="scq_age_m"
)

# Supplementary RBS-R subscales
supp_rbsr <- c(
  rbsr_stereotyped="rbsr_age_m",
  rbsr_selfinj="rbsr_age_m",
  rbsr_compulsive="rbsr_age_m",
  rbsr_ritualistic="rbsr_age_m",
  rbsr_sameness="rbsr_age_m",
  rbsr_restricted="rbsr_age_m"
)

# Supplementary DCDQ subscales
supp_dcdq <- c(
  dcdq_movement="dcdq_age_m",
  dcdq_fine_motor="dcdq_age_m",
  dcdq_coordination="dcdq_age_m"
)

# Supplementary Vineland domains
supp_vineland <- c(
  vineland_communication="vineland_age_m",
  vineland_dls="vineland_age_m",
  vineland_socialization="vineland_age_m",
  vineland_motor="vineland_age_m"
)

main_ord <- c(
  core_reported_cog_test_score_latest="age_mos_at_reported_cog_test_score_latest_year",
  language_level_latest="age_mos_at_language_level_latest_year"
)

main_milestone <- list(
  first_words=c(time="first_words_time_m",event="first_words_event"),
  walk=c(time="walk_time_m",event="walk_event")
)

############################################################
# 4. Ordinal factor order
############################################################

cog_levels <- c("24 - below","25 - 39","40 - 54","55 - 69","70 - 79","80 - 89","90 - 109","110 - 119","120 - 129","130 - above")
language_levels <- c("No words/does not speak","Uses single words meaningfully (for example, to request)","Combines 3 words together into short sentences","Uses longer sentences of his/her own and is able to tell you something that happened")

dat$core_reported_cog_test_score_latest <- factor(dat$core_reported_cog_test_score_latest,levels=cog_levels,ordered=TRUE)
dat$language_level_latest <- factor(dat$language_level_latest,levels=language_levels,ordered=TRUE)

############################################################
# 5. Linear regression
############################################################

fit_lm <- function(y,age,x,pcadj){
  tryCatch({
    cov <- c("sex",age,"batch",if(pcadj) pcs); vars <- unique(c(y,x,cov))
    d <- dat %>% dplyr::select(dplyr::all_of(vars))
    num <- names(d)[vapply(d,is.numeric,logical(1))]; d[num] <- lapply(d[num],function(z){z[!is.finite(z)] <- NA_real_; z})
    d <- d[complete.cases(d),,drop=FALSE] %>% droplevels()
    bad <- names(which(table(d$batch)<2)); if(length(bad)) d <- droplevels(d[!d$batch %in% bad,,drop=FALSE])
    if(nrow(d)==0) stop("no complete cases"); if(length(unique(d[[x]]))<2) stop("exposure has no variation")
    m <- lm(reformulate(c(x,cov),y),data=d); ct <- lmtest::coeftest(m,vcov.=sandwich::vcovHC(m,type="HC3"))
    b <- ct[x,"Estimate"]; se <- ct[x,"Std. Error"]; p <- ct[x,"Pr(>|t|)"]; sd_y <- sd(d[[y]],na.rm=TRUE)
    tibble(phenotype=y,phenotype_type="Continuous",exposure=x,variant_class=unname(exposures[x]),model=ifelse(pcadj,"PC20","NoPC"),N=nrow(d),effect_measure="Beta",estimate=b,beta_std=b/sd_y,phenotype_SD=sd_y,SE=se,CI_low=b-1.96*se,CI_high=b+1.96*se,P=p,excluded_batch=if(length(bad)) paste(bad,collapse=";") else NA_character_,status="OK")
  },error=function(e)tibble(phenotype=y,phenotype_type="Continuous",exposure=x,variant_class=unname(exposures[x]),model=ifelse(pcadj,"PC20","NoPC"),N=NA,effect_measure="Beta",estimate=NA,beta_std=NA,phenotype_SD=NA,SE=NA,CI_low=NA,CI_high=NA,P=NA,excluded_batch=NA_character_,status=conditionMessage(e)))
}

############################################################
# 6. Ordinal logistic regression
############################################################

fit_ord <- function(y,age,x,pcadj){
  tryCatch({
    cov <- c("sex",age,"batch",if(pcadj) pcs); vars <- unique(c(y,x,cov))
    d <- dat %>% dplyr::select(dplyr::all_of(vars)) %>% dplyr::filter(complete.cases(.)) %>% droplevels()
    bad <- names(which(table(d$batch)<2)); if(length(bad)) d <- droplevels(d[!d$batch %in% bad,,drop=FALSE])
    if(nrow(d)==0) stop("no complete cases"); if(length(unique(d[[x]]))<2) stop("exposure has no variation")
    m <- ordinal::clm(reformulate(c(x,cov),y),data=d,link="logit"); ct <- coef(summary(m)); k <- rownames(ct)==x
    b <- ct[k,"Estimate"]; se <- ct[k,"Std. Error"]; p <- 2*pnorm(abs(b/se),lower.tail=FALSE)
    tibble(phenotype=y,phenotype_type="Ordinal",exposure=x,variant_class=unname(exposures[x]),model=ifelse(pcadj,"PC20","NoPC"),N=nrow(d),effect_measure="OR",estimate=exp(b),log_effect=b,SE=se,CI_low=exp(b-1.96*se),CI_high=exp(b+1.96*se),P=p,excluded_batch=if(length(bad)) paste(bad,collapse=";") else NA_character_,status="OK")
  },error=function(e)tibble(phenotype=y,phenotype_type="Ordinal",exposure=x,variant_class=unname(exposures[x]),model=ifelse(pcadj,"PC20","NoPC"),N=NA,effect_measure="OR",estimate=NA,log_effect=NA,SE=NA,CI_low=NA,CI_high=NA,P=NA,excluded_batch=NA_character_,status=conditionMessage(e)))
}

############################################################
# 7. Cox regression
############################################################

fit_cox <- function(time,event,x,pcadj){
  tryCatch({
    cov <- c("sex","batch",if(pcadj) pcs); vars <- unique(c(time,event,x,cov))
    d <- dat %>% dplyr::select(dplyr::all_of(vars))
    num <- names(d)[vapply(d,is.numeric,logical(1))]; d[num] <- lapply(d[num],function(z){z[!is.finite(z)] <- NA_real_; z})
    d <- d[complete.cases(d),,drop=FALSE] %>% droplevels()
    bad <- names(which(table(d$batch)<2)); if(length(bad)) d <- droplevels(d[!d$batch %in% bad,,drop=FALSE])
    if(nrow(d)==0) stop("no complete cases"); if(length(unique(d[[x]]))<2) stop("exposure has no variation"); if(sum(d[[event]]==1)==0) stop("no events")
    f <- as.formula(paste0("Surv(",time,",",event,") ~ ",paste(c(x,cov),collapse="+"))); m <- survival::coxph(f,data=d,ties="efron",x=TRUE); ct <- summary(m)$coefficients
    b <- ct[x,"coef"]; se <- ct[x,"se(coef)"]; p <- ct[x,"Pr(>|z|)"]
    zph <- tryCatch(survival::cox.zph(m),error=function(e) NULL); ph_exp <- if(!is.null(zph) && x %in% rownames(zph$table)) zph$table[x,"p"] else NA_real_; ph_global <- if(!is.null(zph) && "GLOBAL" %in% rownames(zph$table)) zph$table["GLOBAL","p"] else NA_real_
    tibble(phenotype=sub("_time_m$","",time),phenotype_type="Milestone",exposure=x,variant_class=unname(exposures[x]),model=ifelse(pcadj,"PC20","NoPC"),N=nrow(d),events=sum(d[[event]]==1),effect_measure="HR",estimate=exp(b),log_effect=b,SE=se,CI_low=exp(b-1.96*se),CI_high=exp(b+1.96*se),P=p,PH_exposure_P=ph_exp,PH_global_P=ph_global,excluded_batch=if(length(bad)) paste(bad,collapse=";") else NA_character_,status="OK")
  },error=function(e)tibble(phenotype=sub("_time_m$","",time),phenotype_type="Milestone",exposure=x,variant_class=unname(exposures[x]),model=ifelse(pcadj,"PC20","NoPC"),N=NA,events=NA,effect_measure="HR",estimate=NA,log_effect=NA,SE=NA,CI_low=NA,CI_high=NA,P=NA,PH_exposure_P=NA,PH_global_P=NA,excluded_batch=NA_character_,status=conditionMessage(e)))
}

############################################################
# 8. Helper functions
############################################################

run_lm_set <- function(yset,set_name){
  purrr::map_dfr(names(yset),function(y) purrr::map_dfr(names(exposures),function(x) purrr::map_dfr(c(FALSE,TRUE),~fit_lm(y,yset[[y]],x,.x)))) %>% dplyr::mutate(analysis_set=set_name)
}

run_ord_set <- function(yset,set_name){
  purrr::map_dfr(names(yset),function(y) purrr::map_dfr(names(exposures),function(x) purrr::map_dfr(c(FALSE,TRUE),~fit_ord(y,yset[[y]],x,.x)))) %>% dplyr::mutate(analysis_set=set_name)
}

run_cox_set <- function(yset,set_name){
  purrr::map_dfr(names(yset),function(y){z <- yset[[y]]; purrr::map_dfr(names(exposures),function(x) purrr::map_dfr(c(FALSE,TRUE),~fit_cox(unname(z["time"]),unname(z["event"]),x,.x)))}) %>% dplyr::mutate(analysis_set=set_name)
}

############################################################
# 9. Run MAIN analyses
############################################################

main_cont_res <- run_lm_set(main_cont,"Main")
main_ord_res <- run_ord_set(main_ord,"Main")
main_mil_res <- run_cox_set(main_milestone,"Main")
main_res <- bind_rows(main_cont_res,main_ord_res,main_mil_res)

############################################################
# 10. Run SUPPLEMENTARY subscale analyses
############################################################

rbsr_res <- run_lm_set(supp_rbsr,"RBS-R")
dcdq_res <- run_lm_set(supp_dcdq,"DCDQ")
vineland_res <- run_lm_set(supp_vineland,"Vineland")
supp_res <- bind_rows(rbsr_res,dcdq_res,vineland_res)

############################################################
# 11. FDR family definition
############################################################

add_variant_family <- function(x){
  x %>% dplyr::mutate(FDR_family=dplyr::case_when(
    variant_class=="LGD+AM" ~ "Primary_LGD_AM",
    variant_class %in% c("LGD","AM") ~ "Variant_class_LGD_AM",
    variant_class=="SYN" ~ "Negative_control_SYN",
    TRUE ~ NA_character_
  ))
}

############################################################
# 12. MAIN FDR
# 9 main endpoints:
# 5 continuous + 2 ordinal + 2 milestones
############################################################

main_res <- main_res %>% add_variant_family() %>% dplyr::group_by(model,FDR_family) %>% dplyr::mutate(FDR_main=p.adjust(P,method="BH")) %>% dplyr::ungroup()

############################################################
# 13. SUPPLEMENTARY FDR
# Correct separately within each instrument
############################################################

supp_res <- supp_res %>% add_variant_family() %>% dplyr::group_by(model,analysis_set,FDR_family) %>% dplyr::mutate(FDR_scale=p.adjust(P,method="BH")) %>% dplyr::ungroup()

############################################################
# 14. Combine all results
############################################################

all_res <- bind_rows(
  main_res %>% dplyr::mutate(FDR=FDR_main,FDR_scope="Main phenotype panel"),
  supp_res %>% dplyr::mutate(FDR=FDR_scale,FDR_scope=paste0(analysis_set," subscales"))
) %>% dplyr::mutate(variant_class=factor(variant_class,levels=c("LGD+AM","LGD","AM","SYN")))

############################################################
# 15. Main table for manuscript
############################################################

main_table <- main_res %>% dplyr::filter(model=="PC20",status=="OK") %>% dplyr::select(
  phenotype_type,phenotype,variant_class,N,events,effect_measure,estimate,beta_std,CI_low,CI_high,P,FDR_main,FDR_family
)

############################################################
# 16. Supplementary tables
############################################################

supp_rbsr_table <- supp_res %>% dplyr::filter(model=="PC20",analysis_set=="RBS-R",status=="OK") %>% dplyr::select(
  phenotype,variant_class,N,estimate,beta_std,CI_low,CI_high,P,FDR_scale,FDR_family
)

supp_dcdq_table <- supp_res %>% dplyr::filter(model=="PC20",analysis_set=="DCDQ",status=="OK") %>% dplyr::select(
  phenotype,variant_class,N,estimate,beta_std,CI_low,CI_high,P,FDR_scale,FDR_family
)

supp_vineland_table <- supp_res %>% dplyr::filter(model=="PC20",analysis_set=="Vineland",status=="OK") %>% dplyr::select(
  phenotype,variant_class,N,estimate,beta_std,CI_low,CI_high,P,FDR_scale,FDR_family
)

############################################################
# 17. Output workbook
############################################################

openxlsx::write.xlsx(
  list(
    "01_Main_PC20"=main_table,
    "02_Main_ALL"=main_res,
    "03_Supp_RBSR_PC20"=supp_rbsr_table,
    "04_Supp_DCDQ_PC20"=supp_dcdq_table,
    "05_Supp_Vineland_PC20"=supp_vineland_table,
    "06_Supp_ALL"=supp_res,
    "07_All_results"=all_res
  ),
  file.path(outdir,"02_continuous_variant_class_results_FINAL.xlsx"),
  overwrite=TRUE
)

############################################################
# 18. QC
############################################################

cat("\n===== MAIN PC20 =====\n")
print(main_res %>% dplyr::filter(model=="PC20",status=="OK") %>% dplyr::select(phenotype,variant_class,N,effect_measure,estimate,beta_std,P,FDR_main),n=Inf)

cat("\n===== SUPPLEMENTARY PC20 =====\n")
print(supp_res %>% dplyr::filter(model=="PC20",status=="OK") %>% dplyr::select(analysis_set,phenotype,variant_class,N,beta_std,P,FDR_scale),n=Inf)

cat("\n===== MODEL STATUS =====\n")
print(table(all_res$model,all_res$analysis_set,all_res$status=="OK"))

cat("\nDone.\n")
