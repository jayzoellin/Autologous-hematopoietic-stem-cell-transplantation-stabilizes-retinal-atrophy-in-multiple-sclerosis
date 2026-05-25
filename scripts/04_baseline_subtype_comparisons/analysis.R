###############################################################################
# Analysis module: 04 baseline subtype comparisons

###############################################################################

###############################################################################
# Baseline OCT, EDSS, and demographic subtype comparisons
###############################################################################


###############################################################################
# 1. Settings
###############################################################################

input_oct_file <- file.path("data", "data4.xlsx")
input_edss_file <- file.path("data", "data5.xlsx")
input_characteristics_file <- file.path("data", "data6.xlsx")

output_dir <- file.path("results", "baseline_subtype_comparisons")
table_dir <- file.path(output_dir, "tables")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

layer_vars <- c("GCIPL", "INL", "RNFLG", "RNFLT", "RNFLPMB")
subtype_order <- c("RRMS", "SPMS", "PPMS")

layer_name_map <- c(
  "GCIPL" = "GCIPL",
  "INL" = "INL",
  "RNFLG" = "pRNFL-G",
  "RNFLT" = "pRNFL-T",
  "RNFLPMB" = "pRNFL-PMB"
)


###############################################################################
# 2. Packages
###############################################################################

required_packages <- c(
  "readxl", "dplyr", "tidyr", "tibble", "purrr",
  "car", "rstatix", "openxlsx"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]

if (length(missing_packages) > 0) {
  stop("Please install before running: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(car)
  library(rstatix)
  library(openxlsx)
})


###############################################################################
# 3. Helper functions
###############################################################################

clean_layer_name <- function(x) {
  dplyr::recode(x, !!!layer_name_map)
}

safe_min <- function(x) {
  if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
}

safe_max <- function(x) {
  if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
}

safe_mean <- function(x) {
  if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
}

safe_sd <- function(x) {
  if (sum(!is.na(x)) < 2) NA_real_ else sd(x, na.rm = TRUE)
}

safe_median <- function(x) {
  if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
}

choose_continuous_test <- function(df, outcome, group_var = "Subtype") {
  df_test <- df %>%
    filter(!is.na(.data[[outcome]]), !is.na(.data[[group_var]])) %>%
    mutate(!!group_var := factor(.data[[group_var]]))

  if (nrow(df_test) < 3 || n_distinct(df_test[[group_var]]) < 2) {
    return(tibble(
      Variable = outcome,
      Test_Used = NA_character_,
      Assumption_Shapiro_p = NA_real_,
      Assumption_Levene_p = NA_real_,
      Test_Statistic = NA_real_,
      Test_df = NA_real_,
      Test_p_Value = NA_real_
    ))
  }

  formula <- as.formula(paste(outcome, "~", group_var))
  anova_model <- aov(formula, data = df_test)

  shapiro_p <- tryCatch(
    shapiro.test(residuals(anova_model))$p.value,
    error = function(e) NA_real_
  )

  levene_p <- tryCatch(
    car::leveneTest(formula, data = df_test)$`Pr(>F)`[1],
    error = function(e) NA_real_
  )

  use_anova <- !is.na(shapiro_p) && !is.na(levene_p) &&
    shapiro_p > 0.05 && levene_p > 0.05

  if (use_anova) {
    test <- summary(anova_model)[[1]]

    tibble(
      Variable = outcome,
      Test_Used = "One-way ANOVA",
      Assumption_Shapiro_p = shapiro_p,
      Assumption_Levene_p = levene_p,
      Test_Statistic = unname(test[["F value"]][1]),
      Test_df = unname(test[["Df"]][1]),
      Test_p_Value = unname(test[["Pr(>F)"]][1])
    )
  } else {
    test <- kruskal.test(formula, data = df_test)

    tibble(
      Variable = outcome,
      Test_Used = "Kruskal-Wallis test",
      Assumption_Shapiro_p = shapiro_p,
      Assumption_Levene_p = levene_p,
      Test_Statistic = unname(test$statistic),
      Test_df = unname(test$parameter),
      Test_p_Value = test$p.value
    )
  }
}

run_posthoc_if_needed <- function(df, outcome, group_var = "Subtype", main_test_row) {
  df_test <- df %>%
    filter(!is.na(.data[[outcome]]), !is.na(.data[[group_var]])) %>%
    mutate(!!group_var := factor(.data[[group_var]]))

  if (is.na(main_test_row$Test_p_Value) || main_test_row$Test_p_Value >= 0.05) {
    return(tibble(
      Variable = outcome,
      Comparison = character(),
      Estimate = numeric(),
      CI_low = numeric(),
      CI_high = numeric(),
      p_adjusted = numeric(),
      Test_Used = character()
    ))
  }

  formula <- as.formula(paste(outcome, "~", group_var))

  if (main_test_row$Test_Used == "One-way ANOVA") {
    posthoc <- TukeyHSD(aov(formula, data = df_test), group_var)[[group_var]] %>%
      as.data.frame() %>%
      rownames_to_column("Comparison") %>%
      as_tibble() %>%
      transmute(
        Variable = outcome,
        Comparison,
        Estimate = diff,
        CI_low = lwr,
        CI_high = upr,
        p_adjusted = `p adj`,
        Test_Used = "Tukey HSD"
      )
  } else {
    posthoc <- df_test %>%
      rstatix::dunn_test(formula, p.adjust.method = "fdr") %>%
      transmute(
        Variable = outcome,
        Comparison = paste(group1, "vs", group2),
        Estimate = NA_real_,
        CI_low = NA_real_,
        CI_high = NA_real_,
        p_adjusted = p.adj,
        Test_Used = "Dunn test with FDR correction"
      )
  }

  posthoc
}

run_binary_group_test <- function(df, outcome, group_var = "Subtype") {
  tab <- table(df[[outcome]], df[[group_var]], useNA = "no")

  if (all(tab >= 5)) {
    test <- chisq.test(tab)
    tibble(
      Variable = outcome,
      Test_Used = "Chi-square test",
      Test_Statistic = unname(test$statistic),
      Test_df = unname(test$parameter),
      Test_p_Value = test$p.value
    )
  } else {
    test <- fisher.test(tab)
    tibble(
      Variable = outcome,
      Test_Used = "Fisher exact test",
      Test_Statistic = NA_real_,
      Test_df = NA_real_,
      Test_p_Value = test$p.value
    )
  }
}


###############################################################################
# 4. Load and prepare OCT dataset
###############################################################################

oct_data <- readxl::read_excel(input_oct_file) %>%
  mutate(
    Patient = as.factor(Patient),
    side = as.factor(side),
    Subtype = factor(Subtype, levels = subtype_order),
    Gender = as.factor(Gender),
    ON_Patient = case_when(
      "ON_side" %in% names(.) & !is.na(ON_side) & ON_side %in% c("L", "R") ~ 1L,
      TRUE ~ 0L
    )
  )

cat("\nOCT dataset loaded.\n")
cat("Rows:", nrow(oct_data), "\n")
cat("Patients:", n_distinct(oct_data$Patient), "\n\n")


###############################################################################
# 5. Baseline OCT thickness comparisons by subtype
###############################################################################

# One baseline OCT row per patient-eye: closest scan to transplantation, restricted
# to scans before or at transplantation.
baseline_oct <- oct_data %>%
  filter(daysafterTP <= 0) %>%
  group_by(Patient, side) %>%
  slice_min(abs(daysafterTP), n = 1, with_ties = FALSE) %>%
  ungroup()

baseline_oct_summary <- bind_rows(lapply(layer_vars, function(v) {
  baseline_oct %>%
    group_by(Subtype) %>%
    summarise(
      Variable = v,
      Layer = clean_layer_name(v),
      Patients = n_distinct(Patient[!is.na(.data[[v]])]),
      Eyes = sum(!is.na(.data[[v]])),
      Mean = safe_mean(.data[[v]]),
      SD = safe_sd(.data[[v]]),
      Median = safe_median(.data[[v]]),
      Min = safe_min(.data[[v]]),
      Max = safe_max(.data[[v]]),
      .groups = "drop"
    ) %>%
    select(Variable, Layer, everything())
}))

baseline_oct_tests <- bind_rows(lapply(layer_vars, function(v) {
  choose_continuous_test(baseline_oct, v, group_var = "Subtype") %>%
    mutate(Layer = clean_layer_name(Variable), .after = Variable)
}))

baseline_oct_posthoc <- bind_rows(lapply(layer_vars, function(v) {
  test_row <- baseline_oct_tests %>% filter(Variable == v)
  run_posthoc_if_needed(baseline_oct, v, group_var = "Subtype", main_test_row = test_row)
}))

baseline_oct_table <- baseline_oct_summary %>%
  left_join(
    baseline_oct_tests %>%
      select(Variable, Test_Used, Assumption_Shapiro_p, Assumption_Levene_p,
             Test_Statistic, Test_df, Test_p_Value),
    by = "Variable"
  )

cat("\nBaseline OCT summary and subtype tests:\n")
print(baseline_oct_table, width = Inf)


###############################################################################
# 6. Patient-level demographic and baseline clinical comparisons
###############################################################################

patient_data <- oct_data %>%
  distinct(Patient, .keep_all = TRUE) %>%
  mutate(
    ON_Patient = factor(ON_Patient, levels = c(0, 1), labels = c("No", "Yes"))
  )

continuous_baseline_vars <- c("Age_at_transplantation", "TimeEMtoTransplantation")
continuous_baseline_vars <- continuous_baseline_vars[continuous_baseline_vars %in% names(patient_data)]

patient_continuous_summary <- bind_rows(lapply(continuous_baseline_vars, function(v) {
  patient_data %>%
    group_by(Subtype) %>%
    summarise(
      Variable = v,
      Patients = sum(!is.na(.data[[v]])),
      Mean = safe_mean(.data[[v]]),
      SD = safe_sd(.data[[v]]),
      Median = safe_median(.data[[v]]),
      Min = safe_min(.data[[v]]),
      Max = safe_max(.data[[v]]),
      .groups = "drop"
    ) %>%
    select(Variable, everything())
}))

patient_continuous_tests <- bind_rows(lapply(continuous_baseline_vars, function(v) {
  choose_continuous_test(patient_data, v, group_var = "Subtype")
}))

patient_continuous_posthoc <- bind_rows(lapply(continuous_baseline_vars, function(v) {
  test_row <- patient_continuous_tests %>% filter(Variable == v)
  run_posthoc_if_needed(patient_data, v, group_var = "Subtype", main_test_row = test_row)
}))

patient_continuous_table <- patient_continuous_summary %>%
  left_join(patient_continuous_tests, by = "Variable")

gender_counts <- patient_data %>%
  count(Subtype, Gender, name = "Patients") %>%
  group_by(Subtype) %>%
  mutate(Percent = 100 * Patients / sum(Patients)) %>%
  ungroup()

gender_test <- run_binary_group_test(patient_data, "Gender", group_var = "Subtype")

on_counts <- patient_data %>%
  count(Subtype, ON_Patient, name = "Patients") %>%
  group_by(Subtype) %>%
  mutate(Percent = 100 * Patients / sum(Patients)) %>%
  ungroup()

on_test <- run_binary_group_test(patient_data, "ON_Patient", group_var = "Subtype")

cat("\nPatient-level continuous baseline table:\n")
print(patient_continuous_table, width = Inf)
cat("\nGender test:\n")
print(gender_test, width = Inf)
cat("\nON history test:\n")
print(on_test, width = Inf)


###############################################################################
# 7. EDSS processing and baseline EDSS comparison
###############################################################################

edss_raw <- readxl::read_excel(input_edss_file)
characteristics <- readxl::read_excel(input_characteristics_file)

required_edss_cols <- c("patient", "days", "EDSS", "diagnose")
missing_edss_cols <- setdiff(required_edss_cols, names(edss_raw))
if (length(missing_edss_cols) > 0) {
  stop("Missing EDSS columns: ", paste(missing_edss_cols, collapse = ", "))
}

required_characteristic_cols <- c(
  "Patient", "Transplantation_date", "Age_at_transplantation",
  "TimeEMtoTransplantation", "Gender"
)
missing_characteristic_cols <- setdiff(required_characteristic_cols, names(characteristics))
if (length(missing_characteristic_cols) > 0) {
  stop("Missing patient-characteristics columns: ", paste(missing_characteristic_cols, collapse = ", "))
}

characteristics_clean <- characteristics %>%
  mutate(
    Patient = as.factor(Patient),
    patient = as.factor(Patient),
    subtype = if ("Subtyope" %in% names(.)) as.factor(Subtyope) else NA
  ) %>%
  select(
    patient,
    subtype,
    Transplantation_date,
    Age_at_transplantation,
    TimeEMtoTransplantation,
    Gender
  )

edss_data <- edss_raw %>%
  mutate(
    patient = as.factor(patient),
    Patient = as.factor(patient),
    prepost = factor(ifelse(days > 0, "post", "pre")),
    diagnose = factor(diagnose, levels = subtype_order)
  ) %>%
  left_join(characteristics_clean, by = "patient")

common_patients <- intersect(edss_data$Patient, oct_data$Patient)
edss_filtered <- edss_data %>%
  filter(Patient %in% common_patients)

cat("\nEDSS dataset matched to OCT patients.\n")
cat("Patients:", n_distinct(edss_filtered$Patient), "\n\n")

# Last EDSS before transplantation for each patient.
edss_baseline <- edss_filtered %>%
  filter(days < 0, !is.na(EDSS)) %>%
  group_by(patient, diagnose) %>%
  slice_max(days, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(
    patient,
    Subtype = diagnose,
    last_pre_edss = EDSS,
    days_edss = days
  )

edss_baseline_summary <- edss_baseline %>%
  group_by(Subtype) %>%
  summarise(
    Patients = n_distinct(patient),
    mean_EDSS = safe_mean(last_pre_edss),
    sd_EDSS = safe_sd(last_pre_edss),
    median_EDSS = safe_median(last_pre_edss),
    min_EDSS = safe_min(last_pre_edss),
    max_EDSS = safe_max(last_pre_edss),
    mean_days = safe_mean(days_edss),
    sd_days = safe_sd(days_edss),
    median_days = safe_median(days_edss),
    min_days = safe_min(days_edss),
    max_days = safe_max(days_edss),
    .groups = "drop"
  )

edss_baseline_test <- choose_continuous_test(
  edss_baseline,
  outcome = "last_pre_edss",
  group_var = "Subtype"
) %>%
  mutate(Variable = "Baseline EDSS")

edss_baseline_posthoc <- run_posthoc_if_needed(
  edss_baseline,
  outcome = "last_pre_edss",
  group_var = "Subtype",
  main_test_row = edss_baseline_test
) %>%
  mutate(Variable = "Baseline EDSS")

cat("\nBaseline EDSS summary:\n")
print(edss_baseline_summary, width = Inf)
cat("\nBaseline EDSS test:\n")
print(edss_baseline_test, width = Inf)


###############################################################################
# 8. EDSS change from baseline to last recorded follow-up
###############################################################################

edss_change_data <- edss_filtered %>%
  filter(!is.na(EDSS), !is.na(days)) %>%
  group_by(patient, diagnose) %>%
  summarise(
    last_pre_edss = if (any(days < 0)) EDSS[which.max(ifelse(days < 0, days, -Inf))] else NA_real_,
    days_last_pre = if (any(days < 0)) days[which.max(ifelse(days < 0, days, -Inf))] else NA_real_,
    last_recorded_edss = EDSS[which.max(days)],
    days_last_recorded = max(days, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(!is.na(last_pre_edss), !is.na(last_recorded_edss)) %>%
  mutate(
    Subtype = diagnose,
    edss_change = last_recorded_edss - last_pre_edss,
    increase = edss_change > 0,
    decrease = edss_change < 0,
    no_change = edss_change == 0,
    no_increase = edss_change <= 0
  )

edss_change_summary <- edss_change_data %>%
  group_by(Subtype) %>%
  summarise(
    Patients = n_distinct(patient),
    count_increase = sum(increase, na.rm = TRUE),
    count_no_increase = sum(no_increase, na.rm = TRUE),
    count_decrease = sum(decrease, na.rm = TRUE),
    count_stable = sum(no_change, na.rm = TRUE),
    pct_increase = 100 * count_increase / Patients,
    pct_no_increase = 100 * count_no_increase / Patients,
    pct_decrease = 100 * count_decrease / Patients,
    pct_stable = 100 * count_stable / Patients,
    mean_days_last_pre = safe_mean(days_last_pre),
    sd_days_last_pre = safe_sd(days_last_pre),
    mean_days_last_recorded = safe_mean(days_last_recorded),
    sd_days_last_recorded = safe_sd(days_last_recorded),
    .groups = "drop"
  )

edss_change_contingency <- edss_change_data %>%
  mutate(change_category = ifelse(increase, "Increase", "No increase")) %>%
  count(Subtype, change_category) %>%
  pivot_wider(names_from = Subtype, values_from = n, values_fill = 0)

edss_change_matrix <- edss_change_contingency %>%
  select(-change_category) %>%
  as.matrix()
rownames(edss_change_matrix) <- edss_change_contingency$change_category

edss_change_chisq <- suppressWarnings(chisq.test(edss_change_matrix))
edss_change_fisher <- fisher.test(edss_change_matrix)

edss_change_tests <- tibble(
  Test_Used = c("Chi-square test", "Fisher exact test"),
  Test_Statistic = c(unname(edss_change_chisq$statistic), NA_real_),
  Test_df = c(unname(edss_change_chisq$parameter), NA_real_),
  Test_p_Value = c(edss_change_chisq$p.value, edss_change_fisher$p.value)
)

if (any(edss_change_tests$Test_p_Value < 0.05, na.rm = TRUE)) {
  edss_change_posthoc <- edss_change_data %>%
    mutate(change_category = ifelse(increase, "Increase", "No increase")) %>%
    rstatix::pairwise_fisher_test(change_category ~ Subtype, p.adjust.method = "fdr")
} else {
  edss_change_posthoc <- tibble(
    group1 = character(),
    group2 = character(),
    p = numeric(),
    p.adj = numeric(),
    p.adj.signif = character()
  )
}

edss_availability <- tibble(
  Patients_with_pre_EDSS = edss_filtered %>% filter(days < 0, !is.na(EDSS)) %>% summarise(n = n_distinct(patient)) %>% pull(n),
  Patients_with_post_EDSS = edss_filtered %>% filter(days > 0, !is.na(EDSS)) %>% summarise(n = n_distinct(patient)) %>% pull(n)
)

cat("\nEDSS change summary:\n")
print(edss_change_summary, width = Inf)
cat("\nEDSS change tests:\n")
print(edss_change_tests, width = Inf)


###############################################################################
# 9. Export workbook
###############################################################################

wb <- createWorkbook()

addWorksheet(wb, "baseline_oct_rows")
writeData(wb, "baseline_oct_rows", baseline_oct)

addWorksheet(wb, "baseline_oct_summary")
writeData(wb, "baseline_oct_summary", baseline_oct_summary)

addWorksheet(wb, "baseline_oct_tests")
writeData(wb, "baseline_oct_tests", baseline_oct_tests)

addWorksheet(wb, "baseline_oct_posthoc")
writeData(wb, "baseline_oct_posthoc", baseline_oct_posthoc)

addWorksheet(wb, "baseline_oct_table")
writeData(wb, "baseline_oct_table", baseline_oct_table)

addWorksheet(wb, "patient_cont_summary")
writeData(wb, "patient_cont_summary", patient_continuous_summary)

addWorksheet(wb, "patient_cont_tests")
writeData(wb, "patient_cont_tests", patient_continuous_tests)

addWorksheet(wb, "patient_cont_posthoc")
writeData(wb, "patient_cont_posthoc", patient_continuous_posthoc)

addWorksheet(wb, "patient_cont_table")
writeData(wb, "patient_cont_table", patient_continuous_table)

addWorksheet(wb, "gender_counts")
writeData(wb, "gender_counts", gender_counts)

addWorksheet(wb, "gender_test")
writeData(wb, "gender_test", gender_test)

addWorksheet(wb, "on_counts")
writeData(wb, "on_counts", on_counts)

addWorksheet(wb, "on_test")
writeData(wb, "on_test", on_test)

addWorksheet(wb, "edss_baseline_summary")
writeData(wb, "edss_baseline_summary", edss_baseline_summary)

addWorksheet(wb, "edss_baseline_test")
writeData(wb, "edss_baseline_test", edss_baseline_test)

addWorksheet(wb, "edss_baseline_posthoc")
writeData(wb, "edss_baseline_posthoc", edss_baseline_posthoc)

addWorksheet(wb, "edss_change_summary")
writeData(wb, "edss_change_summary", edss_change_summary)

addWorksheet(wb, "edss_change_contingency")
writeData(wb, "edss_change_contingency", edss_change_contingency)

addWorksheet(wb, "edss_change_tests")
writeData(wb, "edss_change_tests", edss_change_tests)

addWorksheet(wb, "edss_change_posthoc")
writeData(wb, "edss_change_posthoc", edss_change_posthoc)

addWorksheet(wb, "edss_availability")
writeData(wb, "edss_availability", edss_availability)

output_file <- file.path(table_dir, "baseline_subtype_comparisons_outputs.xlsx")
saveWorkbook(wb, output_file, overwrite = TRUE)

cat("\nAnalysis complete.\n")
cat("Workbook saved to: ", output_file, "\n", sep = "")
