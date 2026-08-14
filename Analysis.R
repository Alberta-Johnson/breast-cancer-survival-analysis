# ============================================================================
# Breast Cancer Survival Analysis
# SRM 611: Advanced Data Analysis
# Alberta A. Johnson
#
# Reproducible workflow for descriptive statistics, Kaplan-Meier estimation,
# log-rank tests, Cox proportional hazards modeling, and PH diagnostics.
# ============================================================================

# -----------------------------
# 1. Packages
# -----------------------------
required_packages <- c(
  "dplyr", "readr", "tidyr", "janitor", "ggplot2",
  "survival", "survminer", "broom"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Install the following packages before running this script: ",
    paste(missing_packages, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(janitor)
  library(ggplot2)
  library(survival)
  library(survminer)
  library(broom)
})

# -----------------------------
# 2. File paths
# -----------------------------
# The script first looks for data/Breast_Cancer.csv and then for
# Breast_Cancer.csv in the repository root.
data_candidates <- c(
  file.path("data", "Breast_Cancer.csv"),
  "Breast_Cancer.csv"
)

data_path <- data_candidates[file.exists(data_candidates)][1]

if (is.na(data_path)) {
  stop(
    "Breast_Cancer.csv was not found. Place it in the data/ folder ",
    "or in the repository root before running this script."
  )
}

output_dir <- "outputs"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# 3. Load and prepare data
# -----------------------------
bc_raw <- read_csv(data_path, show_col_types = FALSE)
bc <- bc_raw %>% clean_names()

required_columns <- c(
  "age", "race", "marital_status", "t_stage", "n_stage", "x6th_stage",
  "differentiate", "grade", "a_stage", "tumor_size", "estrogen_status",
  "progesterone_status", "regional_node_examined", "reginol_node_positive",
  "survival_months", "status"
)

missing_columns <- setdiff(required_columns, names(bc))
if (length(missing_columns) > 0) {
  stop(
    "The dataset is missing required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

bc <- bc %>%
  mutate(
    status = trimws(status),
    event = case_when(
      status == "Dead" ~ 1L,
      status == "Alive" ~ 0L,
      TRUE ~ NA_integer_
    ),
    grade = factor(grade),
    estrogen_status = factor(estrogen_status),
    progesterone_status = factor(progesterone_status),
    t_stage = factor(t_stage),
    n_stage = factor(n_stage),
    x6th_stage = factor(x6th_stage)
  )

if (anyNA(bc$event)) {
  stop("Unexpected values were found in status. Expected only 'Alive' or 'Dead'.")
}

set_reference <- function(x, reference) {
  x <- factor(x)
  if (reference %in% levels(x)) {
    relevel(x, ref = reference)
  } else {
    x
  }
}

bc <- bc %>%
  mutate(
    grade = set_reference(grade, "1"),
    estrogen_status = set_reference(estrogen_status, "Positive"),
    t_stage = set_reference(t_stage, "T1"),
    n_stage = set_reference(n_stage, "N1"),
    x6th_stage = set_reference(x6th_stage, "IIA")
  )

# -----------------------------
# 4. Data quality and descriptive summaries
# -----------------------------
missing_summary <- data.frame(
  variable = names(bc),
  missing_n = vapply(bc, function(x) sum(is.na(x)), numeric(1))
) %>%
  mutate(missing_percent = 100 * missing_n / nrow(bc))

write_csv(missing_summary, file.path(output_dir, "missingness_summary.csv"))

n_total <- nrow(bc)

event_table <- bc %>%
  count(status, name = "n") %>%
  mutate(percent = 100 * n / sum(n))

write_csv(event_table, file.path(output_dir, "event_status_summary.csv"))

continuous_variables <- c(
  "age", "tumor_size", "regional_node_examined",
  "reginol_node_positive", "survival_months"
)

continuous_summary <- bc %>%
  select(all_of(continuous_variables)) %>%
  pivot_longer(
    cols = everything(),
    names_to = "variable",
    values_to = "value"
  ) %>%
  group_by(variable) %>%
  summarise(
    n = sum(!is.na(value)),
    mean = mean(value, na.rm = TRUE),
    sd = sd(value, na.rm = TRUE),
    median = median(value, na.rm = TRUE),
    min = min(value, na.rm = TRUE),
    max = max(value, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(
  continuous_summary,
  file.path(output_dir, "continuous_variable_summary.csv")
)

categorical_variables <- c(
  "race", "marital_status", "t_stage", "n_stage", "x6th_stage",
  "a_stage", "differentiate", "grade", "estrogen_status",
  "progesterone_status"
)

categorical_summary <- bind_rows(lapply(categorical_variables, function(v) {
  bc %>%
    count(.data[[v]], name = "n") %>%
    mutate(
      variable = v,
      level = as.character(.data[[v]]),
      percent = 100 * n / sum(n)
    ) %>%
    select(variable, level, n, percent)
}))

write_csv(
  categorical_summary,
  file.path(output_dir, "categorical_variable_summary.csv")
)

status_plot <- ggplot(event_table, aes(x = status, y = n, fill = status)) +
  geom_col(width = 0.65, show.legend = FALSE) +
  geom_text(
    aes(label = sprintf("%d (%.1f%%)", n, percent)),
    vjust = -0.35,
    size = 4
  ) +
  labs(
    title = "Breast Cancer Survival Status",
    subtitle = paste0("N = ", n_total),
    x = NULL,
    y = "Number of patients"
  ) +
  theme_minimal(base_size = 11)

ggsave(
  file.path(output_dir, "survival_status.png"),
  plot = status_plot,
  width = 6,
  height = 4,
  dpi = 300
)

# -----------------------------
# 5. Kaplan-Meier analyses and log-rank tests
# -----------------------------
logrank_to_df <- function(logrank_object, comparison_name) {
  df <- length(logrank_object$n) - 1
  data.frame(
    comparison = comparison_name,
    chi_square = unname(logrank_object$chisq),
    df = df,
    p_value = pchisq(logrank_object$chisq, df = df, lower.tail = FALSE)
  )
}

save_km_plot <- function(fit, data, file_name, plot_title) {
  km_plot <- ggsurvplot(
    fit,
    data = data,
    risk.table = TRUE,
    pval = TRUE,
    conf.int = FALSE,
    xlab = "Months",
    ylab = "Survival probability",
    title = plot_title,
    ggtheme = theme_minimal(base_size = 11)
  )

  ggsave(
    file.path(output_dir, file_name),
    plot = km_plot$plot,
    width = 6,
    height = 4.5,
    dpi = 300
  )

  invisible(km_plot)
}

surv_formula_stage <- Surv(survival_months, event) ~ x6th_stage
surv_formula_grade <- Surv(survival_months, event) ~ grade
surv_formula_er <- Surv(survival_months, event) ~ estrogen_status
surv_formula_pr <- Surv(survival_months, event) ~ progesterone_status

fit_stage <- survfit(surv_formula_stage, data = bc)
fit_grade <- survfit(surv_formula_grade, data = bc)
fit_er <- survfit(surv_formula_er, data = bc)
fit_pr <- survfit(surv_formula_pr, data = bc)

lr_stage <- survdiff(surv_formula_stage, data = bc)
lr_grade <- survdiff(surv_formula_grade, data = bc)
lr_er <- survdiff(surv_formula_er, data = bc)
lr_pr <- survdiff(surv_formula_pr, data = bc)

save_km_plot(
  fit_stage, bc, "km_6th_stage.png",
  "Kaplan-Meier Survival by 6th Stage"
)

save_km_plot(
  fit_grade, bc, "km_grade.png",
  "Kaplan-Meier Survival by Grade"
)

save_km_plot(
  fit_er, bc, "km_estrogen_status.png",
  "Kaplan-Meier Survival by Estrogen Status"
)

save_km_plot(
  fit_pr, bc, "km_progesterone_status.png",
  "Kaplan-Meier Survival by Progesterone Status"
)

logrank_results <- bind_rows(
  logrank_to_df(lr_stage, "6th Stage"),
  logrank_to_df(lr_grade, "Grade"),
  logrank_to_df(lr_er, "Estrogen Status"),
  logrank_to_df(lr_pr, "Progesterone Status")
)

write_csv(logrank_results, file.path(output_dir, "logrank_results.csv"))

# -----------------------------
# 6. Cox proportional hazards models
# -----------------------------
cox_stage <- coxph(
  Surv(survival_months, event) ~
    age + tumor_size + grade + estrogen_status +
    reginol_node_positive + x6th_stage,
  data = bc,
  x = TRUE
)

cox_stage_hr <- broom::tidy(
  cox_stage,
  exponentiate = TRUE,
  conf.int = TRUE
) %>%
  transmute(
    term,
    hazard_ratio = estimate,
    conf_low = conf.low,
    conf_high = conf.high,
    p_value = p.value
  ) %>%
  arrange(p_value)

write_csv(
  cox_stage_hr,
  file.path(output_dir, "cox_6th_stage_hazard_ratios.csv")
)

cox_tn <- coxph(
  Surv(survival_months, event) ~
    age + tumor_size + grade + estrogen_status +
    reginol_node_positive + t_stage + n_stage,
  data = bc,
  x = TRUE
)

cox_tn_hr <- broom::tidy(
  cox_tn,
  exponentiate = TRUE,
  conf.int = TRUE
) %>%
  transmute(
    term,
    hazard_ratio = estimate,
    conf_low = conf.low,
    conf_high = conf.high,
    p_value = p.value
  ) %>%
  arrange(p_value)

write_csv(
  cox_tn_hr,
  file.path(output_dir, "cox_tn_stage_hazard_ratios.csv")
)

model_comparison <- data.frame(
  model = c("AJCC 6th Stage", "T Stage + N Stage"),
  AIC = c(AIC(cox_stage), AIC(cox_tn))
)

write_csv(
  model_comparison,
  file.path(output_dir, "cox_model_comparison.csv")
)

# -----------------------------
# 7. Proportional hazards diagnostics
# -----------------------------
ph_stage <- cox.zph(cox_stage)

ph_table <- data.frame(
  covariate = rownames(ph_stage$table),
  ph_stage$table,
  row.names = NULL,
  check.names = FALSE
)

write_csv(
  ph_table,
  file.path(output_dir, "proportional_hazards_test.csv")
)

png(
  file.path(output_dir, "schoenfeld_residual_diagnostics.png"),
  width = 1800,
  height = 1400,
  res = 180
)
plot(ph_stage)
dev.off()

# -----------------------------
# 8. Console summary
# -----------------------------
cat("\nBreast Cancer Survival Analysis\n")
cat("--------------------------------\n")
cat("Sample size:", n_total, "\n\n")

cat("Event status:\n")
print(event_table)

cat("\nLog-rank tests:\n")
print(logrank_results)

cat("\nCox model using AJCC 6th Stage:\n")
print(cox_stage_hr)

cat("\nModel comparison:\n")
print(model_comparison)

cat("\nProportional hazards test:\n")
print(ph_table)

cat("\nAnalysis complete. Results and figures are saved in the outputs/ folder.\n")
