############################################################
# DNM multiple-hit analysis: analysis and result export
# Cohorts: SPARK V2, ASC, SSC
# Primary damaging definition: LGD + AlphaMissense pathogenic (LGD_AM)
# Primary contrast: 2+ vs 1 among damaging-DNM carriers
# Figures are generated separately by 02_make_figures.R
############################################################

rm(list = ls())
options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(broom)
  library(DescTools)
})

# --------------------------- 0. Settings ---------------------------
dnm_file <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "01_base_file/20260901_final_DNM_cleaned.xlsx")
sample_file <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "01_base_file/spark_v2_asc_ssc.xlsx")
gene_ref_file <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "01_base_file/high_confidence_gene_sfari_clinGen.xlsx")
outdir <- file.path(Sys.getenv("NDD_PROJECT_ROOT", unset = getwd()), "04_burden_test/spark_v2_asc_ssc/cleaned_analysis")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cohort_levels <- c("spark_v2", "ASC", "SSC")
status_levels <- c("Sibling", "ASD")
definition_vars <- c(
  "LGD only" = "n_LGD",
  "LGD + MPC>=2" = "n_LGD_MisB",
  "LGD + MPC>=1" = "n_LGD_MisAB",
  "LGD + CADD>=25" = "n_LGD_CADD",
  "LGD + AlphaMissense" = "n_LGD_AM",
  "SYN negative control" = "n_SYN"
)

# --------------------------- 1. Read and standardize ---------------------------
sample_info <- read_excel(sample_file) %>%
  mutate(
    id = as.character(id),
    sfid = as.character(sfid),
    sex = case_when(
      sex %in% c("Male", "M", "male") ~ "Male",
      sex %in% c("Female", "F", "female") ~ "Female",
      TRUE ~ NA_character_
    ),
    Status = case_when(
      Status %in% c("ASD", "Case") ~ "ASD",
      Status %in% c("Sibling", "Sib", "Control") ~ "Sibling",
      TRUE ~ NA_character_
    ),
    cohort = case_when(
      tolower(cohort) %in% c("spark", "spark_v2") ~ "spark_v2",
      toupper(cohort) == "ASC" ~ "ASC",
      toupper(cohort) == "SSC" ~ "SSC",
      TRUE ~ as.character(cohort)
    )
  ) %>%
  filter(cohort %in% cohort_levels, Status %in% status_levels) %>%
  mutate(
    cohort = factor(cohort, levels = cohort_levels),
    Status = factor(Status, levels = status_levels),
    family_id = if_else(is.na(sfid) | sfid == "", paste0(cohort, "_", id),
                        paste0(cohort, "_", sfid))
  )

if (anyDuplicated(sample_info$id)) {
  stop("Sample roster contains duplicated IDs; resolve before analysis.")
}

dnm <- read_excel(dnm_file) %>%
  mutate(
    id = as.character(id),
    cohort = case_when(
      tolower(cohort) %in% c("spark", "spark_v2") ~ "spark_v2",
      toupper(cohort) == "ASC" ~ "ASC",
      toupper(cohort) == "SSC" ~ "SSC",
      TRUE ~ as.character(cohort)
    ),
    MPC_score = as.numeric(MPC_score),
    CADD_phred = as.numeric(CADD_phred),
    AF = as.numeric(AF),
    SNV = nchar(Ref) == 1 & nchar(Alt) == 1,
    rare = is.na(AF) | AF <= 0.001
  ) %>%
  filter(cohort %in% cohort_levels) %>%
  mutate(
    LGD = DNV == "dnLGD",
    MIS = DNV == "dnMIS" & SNV,
    MisB = DNV == "dnMIS" & SNV & !is.na(MPC_score) & MPC_score >= 2,
    MisA = DNV == "dnMIS" & SNV & !is.na(MPC_score) & MPC_score >= 1 & MPC_score < 2,
    CADD25 = DNV == "dnMIS" & SNV & !is.na(CADD_phred) & CADD_phred >= 25,
    AM = DNV == "dnMIS" & SNV & AlphaMissense_pred == "P",
    SYN = DNV == "dnSYN" & SNV,
    LGD_MisAB = LGD | MisA | MisB,
    LGD_MisB = LGD | MisB,
    LGD_CADD = LGD | CADD25,
    LGD_AM = LGD | AM
  )

# QC summaries; person-gene uniqueness is expected in the input.
duplicate_person_gene <- dnm %>%
  count(id, Gene.refGene, name = "n") %>%
  filter(n > 1)
dnm_not_in_roster <- dnm %>% filter(!id %in% sample_info$id)
write.csv(duplicate_person_gene, file.path(outdir, "01_QC_duplicate_person_gene.csv"), row.names = FALSE)
write.csv(dnm_not_in_roster, file.path(outdir, "02_QC_DNM_not_in_roster.csv"), row.names = FALSE)

dnm <- dnm %>% filter(id %in% sample_info$id)

# --------------------------- 2. Person-level burden table ---------------------------
person_hit <- dnm %>%
  group_by(id) %>%
  summarise(
    n_total_DNM = n(),
    n_LGD = sum(LGD, na.rm = TRUE),
    n_MIS = sum(MIS, na.rm = TRUE),
    n_SYN = sum(SYN, na.rm = TRUE),
    n_LGD_MisB = sum(LGD_MisB, na.rm = TRUE),
    n_LGD_MisAB = sum(LGD_MisAB, na.rm = TRUE),
    n_LGD_CADD = sum(LGD_CADD, na.rm = TRUE),
    n_LGD_AM = sum(LGD_AM, na.rm = TRUE),
    .groups = "drop"
  )

person_complete <- sample_info %>%
  left_join(person_hit, by = "id") %>%
  mutate(across(starts_with("n_"), ~replace_na(.x, 0L)),
         n_other_DNM = n_total_DNM - n_LGD_AM,
         n_other_DNM_SYN = n_total_DNM - n_SYN,
         cohort = factor(cohort, levels = cohort_levels),
         sex = factor(sex, levels = c("Female", "Male")))

write.csv(person_complete, file.path(outdir, "03_person_level_analysis_dataset.csv"), row.names = FALSE)

# Sample counts and burden summaries
sample_counts <- person_complete %>% count(cohort, Status, name = "N")
burden_summary <- person_complete %>%
  group_by(cohort, Status) %>%
  summarise(
    N = n(),
    total_DNM = sum(n_total_DNM), mean_DNM = mean(n_total_DNM),
    DNM_carrier = sum(n_total_DNM >= 1), DNM_carrier_rate = mean(n_total_DNM >= 1),
    total_LGD = sum(n_LGD), mean_LGD = mean(n_LGD),
    LGD_carrier = sum(n_LGD >= 1), LGD_carrier_rate = mean(n_LGD >= 1),
    total_MIS = sum(n_MIS), mean_MIS = mean(n_MIS),
    MIS_carrier = sum(n_MIS >= 1), MIS_carrier_rate = mean(n_MIS >= 1),
    total_SYN = sum(n_SYN), mean_SYN = mean(n_SYN),
    SYN_carrier = sum(n_SYN >= 1), SYN_carrier_rate = mean(n_SYN >= 1),
    .groups = "drop"
  )
write.csv(sample_counts, file.path(outdir, "04_sample_counts.csv"), row.names = FALSE)
write.csv(burden_summary, file.path(outdir, "05_burden_summary.csv"), row.names = FALSE)

# --------------------------- 3. Burden distributions and tests ---------------------------
raw_distribution <- imap_dfr(definition_vars, function(v, label) {
  person_complete %>%
    count(cohort, Status, hit = .data[[v]], name = "n") %>%
    group_by(cohort, Status) %>%
    mutate(N = sum(n), prop = n / N, definition = label) %>%
    ungroup()
})
raw_distribution_overall <- imap_dfr(definition_vars, function(v, label) {
  person_complete %>%
    count(Status, hit = .data[[v]], name = "n") %>%
    group_by(Status) %>%
    mutate(N = sum(n), prop = n / N, definition = label) %>%
    ungroup()
})

distribution_012 <- raw_distribution %>%
  mutate(hit_group = case_when(hit == 0 ~ "0", hit == 1 ~ "1", hit >= 2 ~ "2+"),
         hit_group = factor(hit_group, levels = c("0", "1", "2+"))) %>%
  group_by(definition, cohort, Status, hit_group) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  group_by(definition, cohort, Status) %>%
  mutate(N = sum(n), prop = n / N) %>%
  ungroup()

distribution_012_overall <- raw_distribution_overall %>%
  mutate(hit_group = case_when(hit == 0 ~ "0", hit == 1 ~ "1", hit >= 2 ~ "2+"),
         hit_group = factor(hit_group, levels = c("0", "1", "2+"))) %>%
  group_by(definition, Status, hit_group) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  group_by(definition, Status) %>%
  mutate(N = sum(n), prop = n / N) %>%
  ungroup()

test_distribution <- function(dat, grouping) {
  dat %>%
    group_by(across(all_of(grouping))) %>%
    group_modify(~{
      tab <- xtabs(n ~ Status + hit_group, data = .x)
      z <- chisq.test(tab)
      tibble(Chisq = unname(z$statistic), df = unname(z$parameter),
             P = z$p.value, min_expected = min(z$expected))
    }) %>% ungroup()
}
distribution_test_overall <- test_distribution(
  distribution_012_overall %>% mutate(Status = factor(Status, levels = status_levels)),
  "definition"
)
distribution_test_cohort <- test_distribution(
  distribution_012 %>% mutate(Status = factor(Status, levels = status_levels)),
  c("definition", "cohort")
)

write.csv(raw_distribution, file.path(outdir, "06_raw_distribution_by_cohort.csv"), row.names = FALSE)
write.csv(raw_distribution_overall, file.path(outdir, "07_raw_distribution_overall.csv"), row.names = FALSE)
write.csv(distribution_012, file.path(outdir, "08_distribution_0_1_2plus_by_cohort.csv"), row.names = FALSE)
write.csv(distribution_012_overall, file.path(outdir, "09_distribution_0_1_2plus_overall.csv"), row.names = FALSE)
write.csv(distribution_test_overall, file.path(outdir, "10_distribution_global_chisq.csv"), row.names = FALSE)
write.csv(distribution_test_cohort, file.path(outdir, "11_distribution_cohort_chisq.csv"), row.names = FALSE)

# --------------------------- 4. Logistic regression ---------------------------
extract_glm <- function(model, terms, definition, comparison_map) {
  mf <- model.frame(model)
  y <- model.response(mf)
  broom::tidy(model, conf.int = TRUE) %>%
    filter(term %in% terms) %>%
    mutate(
      definition = definition,
      comparison = unname(comparison_map[term]),
      N = nrow(mf), N_ASD = sum(y), N_Sibling = sum(!y),
      OR = exp(estimate), L95 = exp(conf.low), U95 = exp(conf.high)
    ) %>%
    select(definition, comparison, term, N, N_ASD, N_Sibling,
           beta = estimate, SE = std.error, OR, L95, U95, P = p.value)
}

person_complete <- person_complete %>%
  mutate(
    hit_group = factor(case_when(n_LGD_AM == 0 ~ "0", n_LGD_AM == 1 ~ "1", TRUE ~ "2+"),
                       levels = c("0", "1", "2+")),
    syn_group = factor(case_when(n_SYN == 0 ~ "0", n_SYN == 1 ~ "1", TRUE ~ "2+"),
                       levels = c("0", "1", "2+"))
  )

m_lgd_cat <- glm(I(Status == "ASD") ~ hit_group + cohort + sex + n_other_DNM,
                 data = person_complete, family = binomial)
m_lgd_trend <- glm(I(Status == "ASD") ~ n_LGD_AM + cohort + sex + n_other_DNM,
                   data = person_complete, family = binomial)
dat_carrier <- person_complete %>% filter(n_LGD_AM >= 1) %>%
  mutate(additional_hit = as.integer(n_LGD_AM >= 2))
m_lgd_additional <- glm(I(Status == "ASD") ~ additional_hit + cohort + sex + n_other_DNM,
                        data = dat_carrier, family = binomial)

m_syn_cat <- glm(I(Status == "ASD") ~ syn_group + cohort + sex + n_other_DNM_SYN,
                 data = person_complete, family = binomial)
m_syn_trend <- glm(I(Status == "ASD") ~ n_SYN + cohort + sex + n_other_DNM_SYN,
                   data = person_complete, family = binomial)
dat_syn_carrier <- person_complete %>% filter(n_SYN >= 1) %>%
  mutate(additional_hit = as.integer(n_SYN >= 2))
m_syn_additional <- glm(I(Status == "ASD") ~ additional_hit + cohort + sex + n_other_DNM_SYN,
                        data = dat_syn_carrier, family = binomial)

logistic_results <- bind_rows(
  extract_glm(m_lgd_cat, c("hit_group1", "hit_group2+"), "LGD+AM",
              c(hit_group1 = "1 vs 0", `hit_group2+` = "2+ vs 0")),
  extract_glm(m_lgd_trend, "n_LGD_AM", "LGD+AM",
              c(n_LGD_AM = "Per additional hit")),
  extract_glm(m_lgd_additional, "additional_hit", "LGD+AM",
              c(additional_hit = "2+ vs 1 among carriers")),
  extract_glm(m_syn_cat, c("syn_group1", "syn_group2+"), "SYN",
              c(syn_group1 = "1 vs 0", `syn_group2+` = "2+ vs 0")),
  extract_glm(m_syn_trend, "n_SYN", "SYN",
              c(n_SYN = "Per additional hit")),
  extract_glm(m_syn_additional, "additional_hit", "SYN",
              c(additional_hit = "2+ vs 1 among carriers"))
) %>%
  mutate(model_class = case_when(
    comparison %in% c("1 vs 0", "2+ vs 0") ~ "Categorical logistic regression",
    comparison == "Per additional hit" ~ "Continuous-burden logistic regression",
    comparison == "2+ vs 1 among carriers" ~ "Carrier-subset logistic regression"
  )) %>%
  group_by(model_class) %>%
  mutate(FDR_BH = p.adjust(P, method = "BH")) %>%
  ungroup()

write.csv(logistic_results, file.path(outdir, "12_logistic_results_FDR.csv"), row.names = FALSE)

# --------------------------- 5. Cohort interaction and cohort-specific effects ---------------------------
m_no_interaction <- glm(I(Status == "ASD") ~ additional_hit + cohort + sex + n_other_DNM,
                        data = dat_carrier, family = binomial)
m_interaction <- glm(I(Status == "ASD") ~ additional_hit * cohort + sex + n_other_DNM,
                     data = dat_carrier, family = binomial)
lrt <- anova(m_no_interaction, m_interaction, test = "LRT")
cohort_interaction <- tibble(
  test = "additional_hit x cohort interaction",
  Chisq = lrt$Deviance[2], df = lrt$Df[2], P = lrt$`Pr(>Chi)`[2]
)
write.csv(cohort_interaction, file.path(outdir, "13_cohort_interaction_LRT.csv"), row.names = FALSE)

cohort_specific <- imap_dfr(
  list("LGD+AM" = list(count = "n_LGD_AM", other = "n_other_DNM"),
       "SYN" = list(count = "n_SYN", other = "n_other_DNM_SYN")),
  function(vars, definition) {
    imap_dfr(setNames(cohort_levels, cohort_levels), function(cc, cohort_name) {
      x <- person_complete %>% filter(cohort == cohort_name, .data[[vars$count]] >= 1) %>%
        mutate(additional_hit = as.integer(.data[[vars$count]] >= 2),
               other_DNM = .data[[vars$other]])
      m <- glm(I(Status == "ASD") ~ additional_hit + sex + other_DNM,
               data = x, family = binomial)
      mf <- model.frame(m); y <- model.response(mf)
      broom::tidy(m, conf.int = TRUE) %>% filter(term == "additional_hit") %>%
        transmute(definition = definition, cohort = cohort_name, N = nrow(mf),
                  N_ASD = sum(y), N_Sibling = sum(!y), beta = estimate, SE = std.error,
                  OR = exp(estimate), L95 = exp(conf.low), U95 = exp(conf.high), P = p.value)
    })
  }
) %>%
  group_by(definition) %>%
  mutate(FDR_BH = if_else(definition == "LGD+AM", p.adjust(P, "BH"), p.adjust(P, "BH"))) %>%
  ungroup() %>%
  mutate(cohort = factor(cohort, levels = cohort_levels)) %>%
  arrange(definition, cohort)
write.csv(cohort_specific, file.path(outdir, "14_cohort_specific_adjusted_OR.csv"), row.names = FALSE)

# --------------------------- 6. CMH robustness and Breslow-Day homogeneity ---------------------------
make_cmh_data <- function(dat, count_var) {
  dat %>% filter(.data[[count_var]] >= 1) %>%
    mutate(case_f = factor(Status, levels = status_levels),
           hit = factor(ifelse(.data[[count_var]] >= 2, "2+", "1"), levels = c("1", "2+")),
           total_group = factor(case_when(n_total_DNM == 2 ~ "2",
                                          n_total_DNM == 3 ~ "3",
                                          n_total_DNM == 4 ~ "4",
                                          n_total_DNM >= 5 ~ "5+",
                                          TRUE ~ NA_character_),
                                levels = c("2", "3", "4", "5+")))
}
summarise_cmh <- function(dat, strata_var, model_label, definition) {
  tab <- xtabs(reformulate(c("case_f", "hit", strata_var)), data = dat)
  storage.mode(tab) <- "double"
  test <- mantelhaen.test(tab)
  bd <- tryCatch(DescTools::BreslowDayTest(tab), error = function(e) NULL)
  n_strata <- dim(tab)[3]
  informative <- sum(vapply(seq_len(n_strata), function(k) {
    z <- tab[, , k]; all(rowSums(z) > 0) && all(colSums(z) > 0)
  }, logical(1)))
  tibble(
    definition = definition, model = model_label, N = sum(tab),
    N_ASD = sum(tab["ASD", , ]), N_Sibling = sum(tab["Sibling", , ]),
    n_strata = n_strata, n_informative_strata = informative,
    OR = unname(test$estimate), L95 = test$conf.int[1], U95 = test$conf.int[2],
    CMH_P = test$p.value,
    BD_Chisq = if (is.null(bd)) NA_real_ else unname(bd$statistic),
    BD_df = if (is.null(bd)) NA_real_ else unname(bd$parameter),
    BD_P = if (is.null(bd)) NA_real_ else bd$p.value
  )
}

dat_cmh_lgd <- make_cmh_data(dat_carrier, "n_LGD_AM")
dat_cmh_syn <- make_cmh_data(dat_syn_carrier, "n_SYN")
dat_cmh_lgd <- dat_cmh_lgd %>% filter(!is.na(total_group))
dat_cmh_syn <- dat_cmh_syn %>% filter(!is.na(total_group))
dat_cmh_lgd <- dat_cmh_lgd %>% mutate(stratum_cohort = cohort,
                                      stratum_total = total_group,
                                      stratum_joint = interaction(cohort, total_group, drop = TRUE))
dat_cmh_syn <- dat_cmh_syn %>% mutate(stratum_cohort = cohort,
                                      stratum_total = total_group,
                                      stratum_joint = interaction(cohort, total_group, drop = TRUE))

cmh_results <- bind_rows(
  summarise_cmh(make_cmh_data(dat_carrier, "n_LGD_AM"), "cohort", "Cohort-stratified CMH", "LGD+AM"),
  summarise_cmh(dat_cmh_lgd, "total_group", "Total-DNM-stratified CMH", "LGD+AM"),
  summarise_cmh(dat_cmh_lgd, "stratum_joint", "Cohort + total-DNM stratified CMH", "LGD+AM"),
  summarise_cmh(dat_cmh_syn, "stratum_joint", "Cohort + total-DNM stratified CMH", "SYN")
)
write.csv(cmh_results, file.path(outdir, "15_CMH_and_Breslow_Day_results.csv"), row.names = FALSE)

# Total-DNM stratum-specific crude ORs (descriptive sensitivity output)
stratum_or <- dat_cmh_lgd %>%
  count(total_group, case_f, hit, name = "n") %>%
  complete(total_group, case_f, hit, fill = list(n = 0)) %>%
  group_by(total_group) %>%
  group_modify(~{
    tab <- xtabs(n ~ case_f + hit, data = .x)
    if (all(dim(tab) == c(2, 2))) {
      z <- fisher.test(tab)
      tibble(OR = unname(z$estimate), L95 = z$conf.int[1], U95 = z$conf.int[2], P = z$p.value)
    } else tibble(OR = NA_real_, L95 = NA_real_, U95 = NA_real_, P = NA_real_)
  }) %>% ungroup()
write.csv(stratum_or, file.path(outdir, "16_total_DNM_stratum_specific_OR.csv"), row.names = FALSE)

# --------------------------- 7. Alternative damaging definitions ---------------------------
run_definition_sensitivity <- function(count_var, definition) {
  x <- person_complete %>% filter(.data[[count_var]] >= 1) %>%
    mutate(additional_hit = as.integer(.data[[count_var]] >= 2),
           other_DNM = n_total_DNM - .data[[count_var]])
  m <- glm(I(Status == "ASD") ~ additional_hit + cohort + sex + other_DNM,
           data = x, family = binomial)
  mf <- model.frame(m); y <- model.response(mf)
  broom::tidy(m, conf.int = TRUE) %>% filter(term == "additional_hit") %>%
    transmute(definition = definition, comparison = "2+ vs 1 among carriers",
              N = nrow(mf), N_ASD = sum(y), N_Sibling = sum(!y),
              beta = estimate, SE = std.error, OR = exp(estimate),
              L95 = exp(conf.low), U95 = exp(conf.high), P = p.value)
}
definition_sensitivity <- imap_dfr(definition_vars, run_definition_sensitivity) %>%
  mutate(FDR_BH = NA_real_,
         FDR_family = if_else(definition == "SYN", "Negative control", "Alternative damaging definitions"))
idx_damage <- definition_sensitivity$FDR_family == "Alternative damaging definitions"
definition_sensitivity$FDR_BH[idx_damage] <- p.adjust(definition_sensitivity$P[idx_damage], method = "BH")
write.csv(definition_sensitivity, file.path(outdir, "17_definition_sensitivity_2plus_vs1.csv"), row.names = FALSE)

# --------------------------- 8. Exclusion sensitivity: high-confidence LoF genes ---------------------------
run_exclusion_model <- function(dat, label) {
  x <- dat %>% filter(n_LGD_AM >= 1) %>% mutate(additional_hit = as.integer(n_LGD_AM >= 2))
  m <- glm(I(Status == "ASD") ~ additional_hit + cohort + sex + n_other_DNM,
           data = x, family = binomial)
  mf <- model.frame(m); y <- model.response(mf)
  est <- broom::tidy(m, conf.int = TRUE) %>% filter(term == "additional_hit")
  dist <- x %>% count(Status, additional_hit, name = "n") %>%
    group_by(Status) %>% mutate(N_carrier = sum(n), pct = 100*n/N_carrier) %>% ungroup()
  tibble(
    analysis = label, N = nrow(mf), N_ASD = sum(y), N_Sibling = sum(!y),
    beta = est$estimate, SE = est$std.error, OR = exp(est$estimate),
    L95 = exp(est$conf.low), U95 = exp(est$conf.high), P = est$p.value
  ) %>%
    bind_cols(dist %>% filter(Status == "ASD", additional_hit == 0) %>% transmute(ASD_1_n = n, ASD_1_pct = pct),
              dist %>% filter(Status == "ASD", additional_hit == 1) %>% transmute(ASD_2plus_n = n, ASD_2plus_pct = pct),
              dist %>% filter(Status == "Sibling", additional_hit == 0) %>% transmute(Sibling_1_n = n, Sibling_1_pct = pct),
              dist %>% filter(Status == "Sibling", additional_hit == 1) %>% transmute(Sibling_2plus_n = n, Sibling_2plus_pct = pct))
}
# --------------------------- 9. Exclusion sensitivity: SFARI score 1 genes ---------------------------
sfari <- read_excel(gene_ref_file, sheet = 2)
if (!all(c("gene_symbol", "gene_score") %in% names(sfari))) {
  stop("SFARI sheet 2 must contain gene_symbol and gene_score columns.")
}
sfari_score1 <- sfari %>% filter(as.character(gene_score) == "1") %>%
  pull(gene_symbol) %>% unique()

sfari_ids <- dnm %>% filter(Gene.refGene %in% sfari_score1, LGD_AM) %>%
  distinct(id) %>% pull(id)
sfari_exclusion_dat <- person_complete %>% filter(!id %in% sfari_ids)

sfari_sensitivity <- bind_rows(
  run_exclusion_model(person_complete, "Primary analysis"),
  run_exclusion_model(sfari_exclusion_dat, "Exclude SFARI Score 1 LGD+AM carriers")
)
write.csv(sfari_sensitivity, file.path(outdir, "20_SFARI_score1_exclusion_sensitivity.csv"), row.names = FALSE)
write.csv(person_complete %>% mutate(excluded = id %in% sfari_ids) %>% count(cohort, Status, excluded),
          file.path(outdir, "21_SFARI_score1_exclusion_counts.csv"), row.names = FALSE)

# --------------------------- 10. Carrier proportions for figures ---------------------------
carrier_props <- bind_rows(
  dat_carrier %>% mutate(definition = "LGD+AM"),
  dat_syn_carrier %>% mutate(definition = "SYN")
) %>%
  mutate(hit_group = if_else(additional_hit == 1, "2+", "1")) %>%
  count(definition, cohort, Status, hit_group, name = "n") %>%
  group_by(definition, cohort, Status) %>%
  mutate(N_carrier = sum(n), prop = n / N_carrier) %>%
  ungroup()
write.csv(carrier_props, file.path(outdir, "22_carrier_hit_proportions.csv"), row.names = FALSE)

message("Analysis complete. Results saved to: ", outdir)
