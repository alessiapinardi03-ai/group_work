############ Optional task ##############
# Perform PSN communities characterization (survival analysis, enrichment analysis using clinical data from the GDC data portal)

if (!requireNamespace("survival", quietly = TRUE)) install.packages("survival")
if (!requireNamespace("survminer", quietly = TRUE)) install.packages("survminer")
library(SummarizedExperiment)
library(survival)
library(survminer)

data_KIRC_matched <- readRDS("data/data_KIRC_matched.rds")
task5_results     <- readRDS("data/task5_results.rds")

common_patients  <- task5_results$common_patients
comm_expr_common <- factor(membership(task5_results$comm_expr)[common_patients])
comm_snf_vec     <- factor(membership(task5_results$comm_snf)[common_patients])

# 2. Take the clinical data aligned with common_patients (1 row for patient)
clin_raw <- as.data.frame(colData(data_KIRC_matched))
clin_raw$patient_id <- substr(rownames(clin_raw), 1, 12)

# Keep one record for patient (prefering Primary Tumor if available)
if ("sample_type" %in% colnames(clin_raw)) {
  clin_raw <- clin_raw[order(clin_raw$sample_type != "Primary Tumor"), ]
}
clin_df <- clin_raw[!duplicated(clin_raw$patient_id), ]
rownames(clin_df) <- clin_df$patient_id
clin_df <- clin_df[common_patients, , drop = FALSE]

# 3. Survival Variables (Overall Survival in days and months)
# standard fields: days_to_death e days_to_last_follow_up
days_death  <- suppressWarnings(as.numeric(clin_df$days_to_death))
days_follow <- suppressWarnings(as.numeric(clin_df$days_to_last_follow_up))

os_time_days <- ifelse(!is.na(days_death) & days_death > 0, days_death, days_follow)
# Event indicator: 1 = Dead, 0 = Alive
os_status <- ifelse(tolower(as.character(clin_df$vital_status)) == "dead", 1, 0)

valid_surv <- !is.na(os_time_days) & !is.na(os_status) & (os_time_days > 0)

surv_df <- data.frame(
  patient_id = common_patients[valid_surv],
  os_months  = os_time_days[valid_surv] / 30.4375,
  os_status  = os_status[valid_surv],
  comm_expr  = comm_expr_common[valid_surv],
  comm_snf   = comm_snf_vec[valid_surv],
  stringsAsFactors = FALSE
)

# 4. Survival analysis (Kaplan-Meier + Log-Rank test) per Community SNF e Expression
fit_snf <- survfit(Surv(os_months, os_status) ~ comm_snf, data = surv_df)
lr_snf  <- survdiff(Surv(os_months, os_status) ~ comm_snf, data = surv_df)
pval_snf <- 1 - pchisq(lr_snf$chisq, df = length(lr_snf$n) - 1)

fit_expr <- survfit(Surv(os_months, os_status) ~ comm_expr, data = surv_df)
lr_expr  <- survdiff(Surv(os_months, os_status) ~ comm_expr, data = surv_df)
pval_expr <- 1 - pchisq(lr_expr$chisq, df = length(lr_expr$n) - 1)

message("--- SURVIVAL ANALYSIS (Overall Survival) ---")
message("SNF communities log-rank p-value: ", signif(pval_snf, 4))
message("Expression PSN communities log-rank p-value: ", signif(pval_expr, 4))

# Save Kaplan-Meier curve for SNF communities
km_df <- data.frame(
  time    = fit_snf$time,
  surv    = fit_snf$surv,
  upper   = fit_snf$upper,
  lower   = fit_snf$lower,
  strata  = rep(names(fit_snf$strata), fit_snf$strata)
)
km_df$strata <- gsub("^comm_snf=", "SNF Comm. ", km_df$strata)

p_km_snf <- ggplot(km_df, aes(x = time, y = surv, color = strata, fill = strata)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, color = NA) +
  geom_step(linewidth = 1) +
  labs(
    x = "Time (Months)",
    y = "Overall Survival Probability",
    title = "Survival Analysis Across SNF Communities (TCGA-KIRC)",
    subtitle = paste0("Log-rank p = ", signif(pval_snf, 4)),
    color = "Community",
    fill = "Community"
  ) +
  theme_bw()

png("plots/psn_snf_survival_optional.png", width = 2600, height = 2200, res = 300)
print(p_km_snf)
dev.off()

# 5. Clinical enrichment analysis clinic variables
candidate_cat_vars <- intersect(
  c("ajcc_pathologic_stage", "tumor_grade", "gender", "race", "ethnicity", "vital_status"),
  colnames(clin_df)
)

enrichment_results <- list()

for (v in candidate_cat_vars) {
  vec_var <- as.character(clin_df[[v]])
  keep_v  <- !is.na(vec_var) & nzchar(vec_var) & (tolower(vec_var) != "not reported")
  if (sum(keep_v) > 5) {
    f_var <- factor(vec_var[keep_v])
    if (length(levels(f_var)) > 1) {
      tab_snf <- table(SNF_Community = comm_snf_vec[keep_v], Clinical_Var = f_var)
      chi_test <- suppressWarnings(chisq.test(tab_snf))
      test_res <- if (any(chi_test$expected < 5)) {
        fisher.test(tab_snf, simulate.p.value = TRUE, B = 2000)
      } else {
        chi_test
      }
      
      tab_expr <- table(Expr_Community = comm_expr_common[keep_v], Clinical_Var = f_var)
      chi_expr <- suppressWarnings(chisq.test(tab_expr))
      test_expr <- if (any(chi_expr$expected < 5)) {
        fisher.test(tab_expr, simulate.p.value = TRUE, B = 2000)
      } else {
        chi_expr
      }
      
      enrichment_results[[v]] <- list(
        table_snf = tab_snf,
        pval_snf  = test_res$p.value,
        method_snf = test_res$method,
        table_expr = tab_expr,
        pval_expr  = test_expr$p.value,
        method_expr = test_expr$method
      )
      
      message("\nClinical variable: ", v)
      message("  SNF enrichment p-value (", test_res$method, "): ", signif(test_res$p.value, 4))
      print(tab_snf)
      message("  Expression PSN enrichment p-value (", test_expr$method, "): ", signif(test_expr$p.value, 4))
    }
  }
}

# Check on the diagnosis age
if ("age_at_index" %in% colnames(clin_df)) {
  age_num <- suppressWarnings(as.numeric(clin_df$age_at_index))
  keep_age <- !is.na(age_num)
  if (sum(keep_age) > 5) {
    kw_snf  <- kruskal.test(age_num[keep_age] ~ comm_snf_vec[keep_age])
    kw_expr <- kruskal.test(age_num[keep_age] ~ comm_expr_common[keep_age])
    message("\nAge at index (Kruskal-Wallis) - SNF p: ", signif(kw_snf$p.value, 4),
            " | Expr PSN p: ", signif(kw_expr$p.value, 4))
    print(tapply(age_num[keep_age], comm_snf_vec[keep_age], summary))
  }
}

# 6. Save results
saveRDS(
  list(
    surv_df = surv_df,
    pval_snf = pval_snf,
    pval_expr = pval_expr,
    enrichment_results = enrichment_results
  ),
  file = "data/task5_clinical_characterization.rds"
)