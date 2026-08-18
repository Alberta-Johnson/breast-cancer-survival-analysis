# ==========================================
# Missing Data and Multiple Imputation Analysis
# ==========================================

## Packages
library(tidyverse)
library(VIM)        # Data Matrix Plot, Aggregate Plot
library(mice)       # MICE + md.pattern + flux (influx/outflux)
library(naniar)     # Little's MCAR test (mcar_test)
library(broom)      # Tidy tables
library(car)        # VIF
library(lmtest)     # bptest
library(sandwich)   # Robust SEs
library(psych)      # describe
library(xtable)
library(plotrix)
library(ggplot2)
library(mitools)
library(writexl)

## --- Load data
# Use a project-relative data path rather than a machine-specific working directory
data_file <- file.path("data", "CaseStudy1.csv")
if (!file.exists(data_file)) data_file <- "CaseStudy1.csv"
data_case <- read.csv(data_file)

## --- Clean up key labels
data_case$Group <- ifelse(data_case$Group == "Treatment ", "Treatment", "Control")

## Make Group & Gender factors
data_case <- data_case %>%
  mutate(
    Group  = factor(Group, levels = c("Control","Treatment")),
    Gender = if (is.numeric(Gender)) factor(Gender, levels = c(1,2), labels = c("Male","Female")) else factor(Gender)
  )

## --- Create outcome: TFI_Reduction = Pre - Post (if not already present)
if (!"TFI_Reduction" %in% names(data_case)) {
  stopifnot(all(c("Pre_TFI_Score","Post_TFI_Score") %in% names(data_case)))
  data_case <- data_case %>%
    mutate(TFI_Reduction = Pre_TFI_Score - Post_TFI_Score)
}

## --- Fix column name mismatch for duration
if ("Duration_of_tinnitus.years." %in% names(data_case) &&
    !("Duration_of_Tinnitus" %in% names(data_case))) {
  data_case <- dplyr::rename(data_case,
                             Duration_of_Tinnitus = `Duration_of_tinnitus.years.`)
}

## ===========================
## (1) DESCRIPTIVE ANALYSIS
## ===========================

# Describe all variables
describe(data_case)

# Correlation among numeric variables (pairwise complete)
num_df <- data_case %>% select(where(is.numeric))
mcor <- round(cor(num_df, use = "pairwise.complete.obs"), 2)
upper <- mcor; upper[upper.tri(mcor)] <- ""
as.data.frame(upper)

# Gender x Group barplot
k1 <- table(data_case$Gender, data_case$Group)
colnames(k1) <- c("Control","Treatment")
rownames(k1) <- c("Males","Females")
barplot(k1, xlab="", ylab="Count",
        legend = c("Males","Females"),
        args.legend=list(x="topright", inset=c(0.1,0)),
        ylim=c(0, max(colSums(k1)) + 10),
        width=0.3, beside=TRUE, col = c("blue","cyan"))

# Gender pie
table_gender <- table(data_case$Gender)
p_label <- paste(names(table_gender),
                 round(100*table_gender/sum(table_gender), 2), "%")
pie3D(table_gender, labels = p_label, explode=0.1, col = c("cyan","blue"))

## ===========================
## (2) MISSINGNESS EXPLORATION
## ===========================

# (2a) Percent missing per variable
pct_missing <- sapply(data_case, function(x) mean(is.na(x)) * 100) %>% round(2)
pct_missing <- sort(pct_missing, decreasing = TRUE)
print(pct_missing)

# (2b) Aggregate Plot (VIM)
aggr_plot <- aggr(data_case, numbers = TRUE, sortVars = TRUE,
                  cex.axis = .8, gap = 3,
                  ylab = c("Missing data","Pattern"))

# (2c) Data Matrix Plot (VIM)
matrixplot(data_case, sortby = "TFI_Reduction", main = "Data Matrix Plot")

# (2d) Little's MCAR test (naniar) on main analysis variables
vars_for_mcar <- c("TFI_Reduction","Group","HHI_Score","GAD","PHQ","ISI","SWLS",
                   "Hyperacusis","CFQ","Gender","Age","Duration_of_Tinnitus")
stopifnot(all(vars_for_mcar %in% names(data_case)))
naniar::mcar_test(data_case %>% dplyr::select(dplyr::all_of(vars_for_mcar)))

# (2e) Missingness pattern table (mice)
mice::md.pattern(data_case %>% dplyr::select(dplyr::all_of(vars_for_mcar)))

# (2f) Influx / Outflux (mice)
flux_vals <- mice::flux(data_case %>% dplyr::select(dplyr::all_of(vars_for_mcar)))
flux_vals$influx   # var's missingness explained by others
flux_vals$outflux  # var helps explain others' missingness

# (2g) Missingness logistic model (MAR evidence)
data_case <- data_case %>%
  mutate(R_TFI = as.integer(is.na(TFI_Reduction)))  # 1 = missing, 0 = observed

miss_glm <- glm(R_TFI ~ Group + HHI_Score + GAD + PHQ + ISI + SWLS +
                  Hyperacusis + CFQ + Gender + Age + Duration_of_Tinnitus,
                data = data_case, family = binomial)
summary(miss_glm)

## ===========================
## (3) MICE + POOLED REGRESSION (with HC3-robust pooling)
## ===========================

install_if_missing <- function(pkgs){
  to_install <- pkgs[!pkgs %in% installed.packages()[,"Package"]]
  if (length(to_install)) install.packages(to_install, dependencies = TRUE)
  invisible(lapply(pkgs, require, character.only = TRUE))
}
install_if_missing(c("dplyr","mice","car","sandwich","mitools","writexl","xtable","ggplot2","broom"))

## Select variables & set types
imp_vars <- c(
  "TFI_Reduction","Group","HHI_Score","GAD","PHQ","ISI","SWLS",
  "Hyperacusis","CFQ","Gender","Age","Duration_of_Tinnitus"
)
stopifnot(all(imp_vars %in% names(data_case)))
imp_data <- dplyr::select(data_case, dplyr::all_of(imp_vars))

factor_vars <- c("Group","Gender")
imp_data <- imp_data |>
  dplyr::mutate(dplyr::across(dplyr::any_of(factor_vars),
                              ~ if (!is.factor(.x)) factor(.x) else .x))
if ("Group" %in% names(imp_data) && is.factor(imp_data$Group) && "Control" %in% levels(imp_data$Group)) {
  imp_data$Group <- relevel(imp_data$Group, ref = "Control")
}
if ("Gender" %in% names(imp_data) && is.factor(imp_data$Gender) && "Male" %in% levels(imp_data$Gender)) {
  imp_data$Gender <- relevel(imp_data$Gender, ref = "Male")
}



## Build MICE spec
set.seed(2025)
ini  <- mice::mice(imp_data, maxit = 0, print = FALSE)
pred <- ini$predictorMatrix
meth <- ini$method
diag(pred) <- 0   # no self-prediction

num_names <- names(imp_data)[sapply(imp_data, is.numeric)]
meth[num_names] <- "pmm"

for (v in intersect(factor_vars, names(imp_data))) {
  if (any(is.na(imp_data[[v]]))) {
    meth[v] <- if (nlevels(imp_data[[v]]) == 2) "logreg" else "polyreg"
  }
}

imp <- mice::mice(
  imp_data, m = 60, maxit = 20,
  method = meth, predictorMatrix = pred,
  printFlag = TRUE, seed = 2025
)

## Light diagnostics
set.seed(1)
keep_imps <- sort(sample(1:imp$m, min(10, imp$m)))
try(plot(imp, c("TFI_Reduction")), silent = TRUE)
try(mice::densityplot(imp, ~ TFI_Reduction, subset = .imp %in% keep_imps), silent = TRUE)
try(mice::stripplot(imp,  TFI_Reduction ~ .imp, subset = .imp %in% keep_imps,
                    pch = 20, cex = .6), silent = TRUE)

## Fit model across imputations
fit_mi <- with(
  imp,
  lm(TFI_Reduction ~ Group + HHI_Score + GAD + PHQ + ISI + SWLS +
       Hyperacusis + CFQ + Gender + Age + Duration_of_Tinnitus)
)

## Pool results (classical)
pool_mi <- mice::pool(fit_mi)
sum_ci <- summary(pool_mi, conf.int = TRUE, conf.level = 0.95)
cat("\n--- Pooled (classical) coefficients ---\n")
print(sum_ci)

## Pooled R^2
cat("\n--- Pooled R-squared ---\n")
print(mice::pool.r.squared(fit_mi))

## HC3-robust pooled SEs via MIcombine
coef_list <- lapply(fit_mi$analyses, stats::coef)
vcov_list <- lapply(fit_mi$analyses, function(m) sandwich::vcovHC(m, type = "HC3"))
mi_rob <- mitools::MIcombine(results = coef_list, variances = vcov_list)

rob_terms <- names(mi_rob$coefficients)
rob_est   <- as.numeric(mi_rob$coefficients)
rob_se    <- sqrt(diag(mi_rob$variance))
rob_df    <- mi_rob$df
rob_t     <- rob_est / rob_se
rob_p     <- 2 * pt(-abs(rob_t), df = rob_df)
crit      <- qt(0.975, df = rob_df)
rob_lo    <- rob_est - crit * rob_se
rob_hi    <- rob_est + crit * rob_se

robust_summary <- data.frame(
  term = rob_terms,
  estimate = rob_est,
  std.error = rob_se,
  statistic = rob_t,
  df = rob_df,
  p.value = rob_p,
  conf.low = rob_lo,
  conf.high = rob_hi,
  row.names = NULL
)
cat("\n--- Pooled (HC3-robust) coefficients ---\n")
print(robust_summary)

## Export pooled tables
writexl::write_xlsx(
  list(pooled_classical = sum_ci,
       pooled_robust_HC3 = robust_summary),
  path = "mi_pooled_results.xlsx"
)
readr::write_csv(
  broom::tidy(pool_mi, conf.int = TRUE) %>% arrange(p.value),
  "pooled_mi_coefficients.csv"
)
cat('\nExcel written to "mi_pooled_results.xlsx"\n')

## ===========================
## (4) COMPLETE-CASE MODEL & SIDE-BY-SIDE COMPARISON - ROBUST
## ===========================

cc <- data_case %>%
  dplyr::select(dplyr::all_of(imp_vars)) %>%
  tidyr::drop_na() %>%
  droplevels()

# factor levels after CC
fac_vars_cc <- names(Filter(is.factor, cc))
lvl_info <- lapply(cc[fac_vars_cc], levels)
print(lvl_info)


# detect single-level factors
single_level_factors <- fac_vars_cc[sapply(cc[fac_vars_cc], function(x) nlevels(x) < 2)]
if (length(single_level_factors) > 0) {
  message("Complete-case factors with only one level dropped from CC model: ",
          paste(single_level_factors, collapse = ", "))
}

# build predictors excluding single-level factors
predictors_cc <- c("Group","HHI_Score","GAD","PHQ","ISI","SWLS",
                   "Hyperacusis","CFQ","Gender","Age","Duration_of_Tinnitus")
predictors_cc <- setdiff(predictors_cc, single_level_factors)
stopifnot(length(predictors_cc) > 0)

form_cc <- reformulate(termlabels = predictors_cc, response = "TFI_Reduction")
form_cc

fit_cc <- lm(form_cc, data = cc)
summary(fit_cc)

cc_tidy <- broom::tidy(fit_cc, conf.int = TRUE) %>%
  dplyr::mutate(model = "Complete cases")

mi_tidy <- broom::tidy(pool_mi, conf.int = TRUE, conf.level = 0.95) %>%
  dplyr::mutate(model = "MI (pooled)")

compare_models <- dplyr::bind_rows(mi_tidy, cc_tidy) %>%
  dplyr::select(model, term, estimate, std.error, conf.low, conf.high, p.value) %>%
  dplyr::arrange(term, model)
compare_models
readr::write_csv(compare_models, "compare_mi_vs_cc.csv")

if (any(compare_models$term == "GroupTreatment")) {
  comp_group <- compare_models %>% dplyr::filter(term == "GroupTreatment")
  print(comp_group)
} else {
  message("Note: 'GroupTreatment' not present in CC model (likely single-level Group after CC filtering). ",
          "Interpret treatment effect from MI-pooled results instead.")
}

## ===========================
## (5) DIAGNOSTICS & ASSUMPTIONS
## ===========================

comp1 <- mice::complete(imp, 1)
diag_mod <- lm(
  TFI_Reduction ~ Group + HHI_Score + GAD + PHQ + ISI + SWLS +
    Hyperacusis + CFQ + Gender + Age + Duration_of_Tinnitus,
  data = comp1
)

# VIF
vif_vals <- car::vif(diag_mod); print(vif_vals)
# Residuals
op <- par(mfrow = c(2,2)); plot(diag_mod); par(op)
# Breusch-Pagan
bp <- lmtest::bptest(diag_mod); bp
# HC3 robust SEs
hc3_tab <- lmtest::coeftest(diag_mod, vcov = sandwich::vcovHC(diag_mod, type = "HC3")); hc3_tab

capture.output(vif_vals, file = "diagnostics_vif.txt")
capture.output(bp, file = "diagnostics_breusch_pagan.txt")
capture.output(hc3_tab, file = "diagnostics_hc3_coeftest.txt")

## ===========================
## (6) COEFFICIENT FOREST PLOT (POOLED MI)
## ===========================

coef_plot <- mi_tidy %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::mutate(term = factor(term, levels = rev(unique(term))))

ggplot2::ggplot(coef_plot,
                ggplot2::aes(x = estimate, y = term)) +
  ggplot2::geom_point() +
  ggplot2::geom_errorbarh(ggplot2::aes(xmin = conf.low, xmax = conf.high), height = 0.2) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
  ggplot2::labs(
    title = "Pooled MI Coefficients with 95% CIs",
    x = "Estimate", y = NULL
  ) +
  ggplot2::theme_minimal(base_size = 12)

ggplot2::ggsave("coef_forest_mi.png", width = 8, height = 5, dpi = 300)

## ===========================
## (7) PATTERN-MIXTURE x SENSITIVITY (MNAR CHECK)
## ===========================

refit_with_delta <- function(imp_fit, deltas = c(-5, -2, 2, 5)) {
  # original missing indicator from the mids data
  orig <- imp_fit$call$data
  # safer: reconstruct from the original data used for imputation
  # Using TFI_Reduction in data_case (same rows as imp_data)
  R_TFI_origmiss <- as.integer(is.na(imp_data$TFI_Reduction))
  
  out_list <- list()
  for (delta in deltas) {
    adj_analyses <- lapply(imp_fit$analyses, function(m) {
      df <- model.frame(m)
      df$TFI_Reduction <- df$TFI_Reduction + ifelse(R_TFI_origmiss == 1, delta, 0)
      update(m, data = df)
    })
    
    pool_adj <- mitools::MIcombine(
      results  = lapply(adj_analyses, stats::coef),
      variances = lapply(adj_analyses, function(mod) vcov(mod))
    )
    
    terms <- names(pool_adj$coefficients)
    est   <- as.numeric(pool_adj$coefficients)
    se    <- sqrt(diag(pool_adj$variance))
    df    <- pool_adj$df
    tval  <- est/se
    pval  <- 2 * pt(-abs(tval), df = df)
    crit  <- qt(0.975, df = df)
    lo    <- est - crit*se
    hi    <- est + crit*se
    
    res_tab <- tibble::tibble(
      delta = delta,
      term = terms,
      estimate = est,
      std.error = se,
      df = df,
      statistic = tval,
      p.value = pval,
      conf.low = lo,
      conf.high = hi
    )
    out_list[[as.character(delta)]] <- res_tab
  }
  dplyr::bind_rows(out_list, .id = "delta_label")
}

delta_results <- refit_with_delta(fit_mi, deltas = c(-5, -2, 2, 5))

delta_group <- delta_results %>%
  dplyr::filter(term == "GroupTreatment") %>%
  dplyr::arrange(delta)
delta_group
readr::write_csv(delta_group, "sensitivity_delta_group.csv")

ggplot2::ggplot(delta_group,
                ggplot2::aes(x = delta, y = estimate)) +
  ggplot2::geom_point() +
  ggplot2::geom_errorbar(ggplot2::aes(ymin = conf.low, ymax = conf.high), width = 0.15) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
  ggplot2::labs(
    title = "Sensitivity of Group Effect to x-Shift of Imputed TFI_Reduction",
    x = "x added to imputed TFI_Reduction (only originally-missing rows)",
    y = "Estimate (GroupTreatment)"
  ) +
  ggplot2::theme_minimal(base_size = 12)
ggplot2::ggsave("sensitivity_group_delta.png", width = 7, height = 4.5, dpi = 300)

## ===========================
## (8) KEY SUMMARIES FOR REPORT
## ===========================
pool_df <- broom::tidy(pool_mi, conf.int = TRUE)
group_row <- dplyr::filter(pool_df, term == "GroupTreatment")

readr::write_csv(pool_df %>% dplyr::arrange(p.value),
                 "pooled_mi_coefficients.csv")

cat("\n\n==== KEY SUMMARIES ====\n")
cat("\nPooled (classical) treatment effect (GroupTreatment):\n"); print(group_row)
cat("\nComplete-case model summary (GroupTreatment):\n")
if (exists("comp_group")) print(comp_group) else print("No Group term in CC model.")
cat("\nPooled R-squared:\n"); print(mice::pool.r.squared(fit_mi))
cat("\nVIF (comp1):\n"); print(vif_vals)
cat("\nBreusch-Pagan test:\n"); print(bp)
cat("\nSensitivity (x) for GroupTreatment:\n"); print(delta_group)
