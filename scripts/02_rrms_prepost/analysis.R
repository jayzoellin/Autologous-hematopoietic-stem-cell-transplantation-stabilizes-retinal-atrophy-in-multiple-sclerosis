###############################################################################
# Analysis module: 02 rrms prepost
###############################################################################

############################################################
# RRMS pre/post-aHSCT longitudinal OCT analysis
#
# Purpose:
#   This script reproduces the RRMS pre/post-aHSCT longitudinal analyses,
#   timing sensitivity analyses, outlier sensitivity analyses, and
#   supplementary forest plots used for the manuscript/reviewer response.
############################################################


############################################################
# 1. Settings
############################################################

input_file <- file.path("data", "data2.xlsx")

base_output_dir <- file.path("results", "primary_ahsct_vs_control")
output_dir <- file.path(base_output_dir, "rrms_prepost")
table_dir <- file.path(output_dir, "tables")
figure_dir <- file.path(output_dir, "figures")

for (d in c(output_dir, table_dir, figure_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

variables_of_interest <- c("GCL", "INL", "GCIPL", "IPL", "RNFLG", "RNFLT", "RNFLPMB")
key_plot_layers <- c("RNFLG", "RNFLT", "RNFLPMB", "GCIPL", "INL")

layer_name_map <- c(
  "RNFLG"   = "pRNFL-G",
  "RNFLT"   = "pRNFL-T",
  "RNFLPMB" = "pRNFL-PMB",
  "GCIPL"   = "GCIPL",
  "INL"     = "INL",
  "GCL"     = "GCL",
  "IPL"     = "IPL"
)

plot_layer_order <- c("pRNFL-G", "pRNFL-T", "pRNFL-PMB", "GCIPL", "INL")

pre_retention_levels <- c(100, 90, 80)
outlier_cutoff_main <- 2


############################################################
# 2. Packages
############################################################

required_packages <- c(
  "readxl",
  "dplyr",
  "tidyr",
  "tibble",
  "purrr",
  "ggplot2",
  "forcats",
  "cowplot",
  "scales",
  "lme4",
  "lmerTest",
  "MuMIn",
  "openxlsx",
  "svglite", 
  "magick"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]

if (length(missing_packages) > 0) {
  stop(
    "Please install the following packages before running this script: ",
    paste(missing_packages, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(ggplot2)
  library(forcats)
  library(cowplot)
  library(scales)
  library(lme4)
  library(lmerTest)
  library(MuMIn)
  library(openxlsx)
  library(magick)
  library(svglite)
})


############################################################
# 3. General helper functions
############################################################

clean_layer_name <- function(x) {
  dplyr::recode(x, !!!layer_name_map)
}

format_p <- function(p) {
  dplyr::case_when(
    is.na(p) ~ "p = NA",
    p < 0.001 ~ "p < 0.001",
    TRUE ~ paste0("p = ", sprintf("%.3f", p))
  )
}

make_eye_id <- function(patient, side) {
  interaction(patient, side, drop = TRUE)
}

plot_theme_clean <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_line(linewidth = 0.25, color = "grey85"),
      strip.text = element_text(face = "bold", size = base_size),
      axis.title.x = element_text(size = base_size, face = "bold"),
      axis.title.y = element_blank(),
      axis.text.x = element_text(size = base_size - 1),
      axis.text.y = element_text(size = base_size - 1),
      legend.position = "top",
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1),
      plot.title = element_text(face = "bold", hjust = 0.5, size = base_size + 1),
      plot.margin = margin(8, 55, 8, 8)
    )
}

save_plot_multi <- function(plot_obj, filename_stem, out_dir,
                            width = 13, height = 9, dpi = 600,
                            compression = "lzw", bg = "white") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  ggsave(
    filename = file.path(out_dir, paste0(filename_stem, ".tiff")),
    plot = plot_obj,
    width = width,
    height = height,
    dpi = dpi,
    compression = compression,
    bg = bg
  )
  
  ggsave(
    filename = file.path(out_dir, paste0(filename_stem, ".png")),
    plot = plot_obj,
    width = width,
    height = height,
    dpi = dpi,
    bg = bg
  )
  
  ggsave(
    filename = file.path(out_dir, paste0(filename_stem, ".pdf")),
    plot = plot_obj,
    width = width,
    height = height,
    bg = bg
  )
}

prepare_input_data <- function(df) {
  required_cols <- c(
    "Patient", "side", "Subtype", "Gender",
    "Transplant_Status", "daysafterTP", "Age_at_transplantation"
  )
  
  missing_cols <- setdiff(required_cols, names(df))
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }
  
  df <- df %>%
    mutate(
      Patient = as.factor(Patient),
      side = as.factor(side),
      Subtype = as.factor(Subtype),
      Gender = as.factor(Gender),
      Transplant_Status = as.factor(Transplant_Status)
    )
  
  if (!("Post" %in% levels(df$Transplant_Status))) {
    stop(
      "Transplant_Status must contain level 'Post'. Current levels are: ",
      paste(levels(df$Transplant_Status), collapse = ", ")
    )
  }
  
  df <- df %>%
    mutate(Transplant_Status = relevel(Transplant_Status, ref = "Post"))
  
  if (!("daysafterTP_scaled" %in% names(df))) {
    df <- df %>% mutate(daysafterTP_scaled = as.numeric(scale(daysafterTP)))
  }
  
  if (!("Age_at_transplantation_scaled" %in% names(df))) {
    df <- df %>% mutate(Age_at_transplantation_scaled = as.numeric(scale(Age_at_transplantation)))
  }
  
  df
}


############################################################
# 4. Core model functions
############################################################

# Fits the main RRMS pre/post model for one OCT outcome.
fit_rrms_prepost_model <- function(data, outcome, reml = TRUE) {
  df <- data %>%
    filter(Subtype == "RRMS", !is.na(.data[[outcome]]))
  
  full_formula <- as.formula(
    paste0(
      outcome,
      " ~ daysafterTP_scaled * Transplant_Status + ",
      "Gender + Age_at_transplantation_scaled + ",
      "(1 | Patient:side)"
    )
  )
  
  reduced_formula <- as.formula(
    paste0(
      outcome,
      " ~ daysafterTP_scaled + Transplant_Status + ",
      "Gender + Age_at_transplantation_scaled + ",
      "(1 | Patient:side)"
    )
  )
  
  model_full <- lmer(full_formula, data = df, REML = reml, na.action = na.exclude)
  model_reduced <- lmer(reduced_formula, data = df, REML = reml, na.action = na.exclude)
  
  list(
    data = df,
    full = model_full,
    reduced = model_reduced,
    lrt = anova(model_reduced, model_full)
  )
}

# Fits REML models for estimates and ML models for LRTs between
# fixed-effect structures.
fit_rrms_prepost_model_estimate_and_lrt <- function(data, outcome) {
  fit_reml <- fit_rrms_prepost_model(data, outcome, reml = TRUE)
  fit_ml <- fit_rrms_prepost_model(data, outcome, reml = FALSE)
  
  list(
    data = fit_reml$data,
    full_reml = fit_reml$full,
    reduced_reml = fit_reml$reduced,
    full_ml = fit_ml$full,
    reduced_ml = fit_ml$reduced,
    lrt_ml = anova(fit_ml$reduced, fit_ml$full)
  )
}

# Converts model coefficients from the scaled time axis to µm/year.
# With Post as reference:
#   post slope = beta_daysafterTP_scaled
#   pre slope  = beta_daysafterTP_scaled + beta_interaction
#   post - pre = -beta_interaction
extract_rrms_prepost_summary <- function(fit_obj, outcome, sd_days,
                                         analysis_label,
                                         max_pre_days_allowed = NA_real_,
                                         pre_retention_percent = NA_real_) {
  model_full <- fit_obj$full_reml
  lrt <- fit_obj$lrt_ml
  fe <- summary(model_full)$coefficients
  V <- vcov(model_full)
  
  interaction_name <- "daysafterTP_scaled:Transplant_StatusPre"
  
  if (!("daysafterTP_scaled" %in% rownames(fe))) {
    stop("daysafterTP_scaled coefficient not found for outcome: ", outcome)
  }
  
  if (!(interaction_name %in% rownames(fe))) {
    stop(
      "Interaction term not found for outcome: ", outcome,
      ". Check Transplant_Status reference level and factor labels."
    )
  }
  
  beta_time <- fe["daysafterTP_scaled", "Estimate"]
  beta_int <- fe[interaction_name, "Estimate"]
  
  slope_post_scaled <- beta_time
  slope_pre_scaled <- beta_time + beta_int
  diff_scaled <- -beta_int
  
  se_post_scaled <- sqrt(V["daysafterTP_scaled", "daysafterTP_scaled"])
  se_pre_scaled <- sqrt(
    V["daysafterTP_scaled", "daysafterTP_scaled"] +
      V[interaction_name, interaction_name] +
      2 * V["daysafterTP_scaled", interaction_name]
  )
  se_diff_scaled <- sqrt(V[interaction_name, interaction_name])
  
  conversion <- 365 / sd_days
  
  slope_pre_year <- slope_pre_scaled * conversion
  slope_post_year <- slope_post_scaled * conversion
  diff_year <- diff_scaled * conversion
  
  se_pre_year <- se_pre_scaled * conversion
  se_post_year <- se_post_scaled * conversion
  se_diff_year <- se_diff_scaled * conversion
  
  r2 <- MuMIn::r.squaredGLMM(model_full)
  
  tibble(
    Analysis = analysis_label,
    Variable = outcome,
    Layer = clean_layer_name(outcome),
    N_rows = nrow(fit_obj$data),
    N_patients = n_distinct(fit_obj$data$Patient),
    N_eyes = n_distinct(make_eye_id(fit_obj$data$Patient, fit_obj$data$side)),
    AIC_ML = AIC(fit_obj$full_ml),
    BIC_ML = BIC(fit_obj$full_ml),
    R2_conditional_REML = r2[1, "R2c"],
    R2_marginal_REML = r2[1, "R2m"],
    Pre_abs_year = slope_pre_year,
    Post_abs_year = slope_post_year,
    Difference_year_Post_minus_Pre = diff_year,
    Pre_SE_year = se_pre_year,
    Post_SE_year = se_post_year,
    Difference_SE_year = se_diff_year,
    Pre_CI95_low = slope_pre_year - 1.96 * se_pre_year,
    Pre_CI95_high = slope_pre_year + 1.96 * se_pre_year,
    Post_CI95_low = slope_post_year - 1.96 * se_post_year,
    Post_CI95_high = slope_post_year + 1.96 * se_post_year,
    Diff_CI95_low = diff_year - 1.96 * se_diff_year,
    Diff_CI95_high = diff_year + 1.96 * se_diff_year,
    LRT_Chisq = lrt$Chisq[2],
    LRT_df = lrt$Df[2],
    P_Value_LRT = lrt$`Pr(>Chisq)`[2],
    Max_pre_days_allowed = max_pre_days_allowed,
    Pre_retention_percent = pre_retention_percent
  )
}

run_all_rrms_models <- function(data, analysis_label,
                                max_pre_days_allowed = NA_real_,
                                pre_retention_percent = NA_real_) {
  bind_rows(
    lapply(variables_of_interest, function(v) {
      fit_obj <- fit_rrms_prepost_model_estimate_and_lrt(data, v)
      extract_rrms_prepost_summary(
        fit_obj = fit_obj,
        outcome = v,
        sd_days = sd_daysafterTP_full,
        analysis_label = analysis_label,
        max_pre_days_allowed = max_pre_days_allowed,
        pre_retention_percent = pre_retention_percent
      )
    })
  )
}

############################################################
# 5. Dataset and timing summaries
############################################################

make_overall_rrms_summary <- function(df) {
  df_rrms <- df %>% filter(Subtype == "RRMS")
  
  tibble(
    Dataset = "Full RRMS dataset",
    N_patients = n_distinct(df_rrms$Patient),
    N_eyes = n_distinct(make_eye_id(df_rrms$Patient, df_rrms$side)),
    N_rows = nrow(df_rrms),
    N_pre_rows = sum(df_rrms$daysafterTP < 0, na.rm = TRUE),
    N_post_rows = sum(df_rrms$daysafterTP >= 0, na.rm = TRUE),
    Median_daysafterTP = median(df_rrms$daysafterTP, na.rm = TRUE),
    IQR_daysafterTP = IQR(df_rrms$daysafterTP, na.rm = TRUE),
    Median_age_at_transplantation = median(df_rrms$Age_at_transplantation, na.rm = TRUE),
    IQR_age_at_transplantation = IQR(df_rrms$Age_at_transplantation, na.rm = TRUE)
  )
}

make_layer_nonmissing_summary <- function(df) {
  bind_rows(lapply(variables_of_interest, function(v) {
    df_rrms <- df %>% filter(Subtype == "RRMS")
    tibble(
      Variable = v,
      Layer = clean_layer_name(v),
      N_nonmissing_total = sum(!is.na(df_rrms[[v]])),
      N_nonmissing_pre = sum(!is.na(df_rrms[[v]]) & df_rrms$daysafterTP < 0, na.rm = TRUE),
      N_nonmissing_post = sum(!is.na(df_rrms[[v]]) & df_rrms$daysafterTP >= 0, na.rm = TRUE)
    )
  }))
}

make_eye_level_counts <- function(df) {
  df %>%
    filter(Subtype == "RRMS") %>%
    group_by(Patient, side) %>%
    summarise(
      n_pre = sum(daysafterTP < 0, na.rm = TRUE),
      n_post = sum(daysafterTP >= 0, na.rm = TRUE),
      .groups = "drop"
    )
}

make_pre_timing_descriptors <- function(df) {
  df %>%
    filter(Subtype == "RRMS", !is.na(daysafterTP)) %>%
    group_by(Patient, side) %>%
    summarise(
      n_pre_scans = sum(daysafterTP < 0, na.rm = TRUE),
      n_post_scans = sum(daysafterTP >= 0, na.rm = TRUE),
      closest_pre_day = ifelse(
        any(daysafterTP < 0),
        max(daysafterTP[daysafterTP < 0], na.rm = TRUE),
        NA_real_
      ),
      earliest_pre_day = ifelse(
        any(daysafterTP < 0),
        min(daysafterTP[daysafterTP < 0], na.rm = TRUE),
        NA_real_
      ),
      pre_followup_span_days = ifelse(
        sum(daysafterTP < 0, na.rm = TRUE) >= 2,
        max(daysafterTP[daysafterTP < 0], na.rm = TRUE) -
          min(daysafterTP[daysafterTP < 0], na.rm = TRUE),
        NA_real_
      ),
      .groups = "drop"
    ) %>%
    mutate(
      closest_pre_days_to_tp_abs = abs(closest_pre_day),
      earliest_pre_days_to_tp_abs = abs(earliest_pre_day)
    )
}

make_pre_timing_summary_tables <- function(df) {
  eye_timing <- make_pre_timing_descriptors(df)
  
  eye_count_table <- eye_timing %>%
    mutate(
      pre_scan_category = case_when(
        n_pre_scans == 0 ~ "0",
        n_pre_scans == 1 ~ "1",
        n_pre_scans == 2 ~ "2",
        n_pre_scans == 3 ~ "3",
        n_pre_scans >= 4 ~ "4+"
      )
    ) %>%
    count(pre_scan_category, name = "N_eyes") %>%
    arrange(match(pre_scan_category, c("0", "1", "2", "3", "4+")))
  
  patient_timing <- df %>%
    filter(Subtype == "RRMS", !is.na(daysafterTP)) %>%
    group_by(Patient) %>%
    summarise(
      n_pre_scans_patient = sum(daysafterTP < 0, na.rm = TRUE),
      closest_pre_day_patient = ifelse(
        any(daysafterTP < 0),
        max(daysafterTP[daysafterTP < 0], na.rm = TRUE),
        NA_real_
      ),
      earliest_pre_day_patient = ifelse(
        any(daysafterTP < 0),
        min(daysafterTP[daysafterTP < 0], na.rm = TRUE),
        NA_real_
      ),
      pre_followup_span_days_patient = ifelse(
        sum(daysafterTP < 0, na.rm = TRUE) >= 2,
        max(daysafterTP[daysafterTP < 0], na.rm = TRUE) -
          min(daysafterTP[daysafterTP < 0], na.rm = TRUE),
        NA_real_
      ),
      .groups = "drop"
    ) %>%
    mutate(
      closest_pre_days_to_tp_abs_patient = abs(closest_pre_day_patient),
      earliest_pre_days_to_tp_abs_patient = abs(earliest_pre_day_patient)
    )
  
  patient_count_table <- patient_timing %>%
    mutate(
      pre_scan_category = case_when(
        n_pre_scans_patient == 0 ~ "0",
        n_pre_scans_patient == 1 ~ "1",
        n_pre_scans_patient == 2 ~ "2",
        n_pre_scans_patient == 3 ~ "3",
        n_pre_scans_patient >= 4 ~ "4+"
      )
    ) %>%
    count(pre_scan_category, name = "N_patients") %>%
    arrange(match(pre_scan_category, c("0", "1", "2", "3", "4+")))
  
  eye_summary <- eye_timing %>%
    summarise(
      N_eyes = n(),
      Eyes_with_any_pre = sum(n_pre_scans >= 1, na.rm = TRUE),
      Eyes_with_2plus_pre = sum(n_pre_scans >= 2, na.rm = TRUE),
      Median_closest_pre_day_abs = median(closest_pre_days_to_tp_abs, na.rm = TRUE),
      IQR_closest_pre_day_abs = IQR(closest_pre_days_to_tp_abs, na.rm = TRUE),
      Median_earliest_pre_day_abs = median(earliest_pre_days_to_tp_abs, na.rm = TRUE),
      IQR_earliest_pre_day_abs = IQR(earliest_pre_days_to_tp_abs, na.rm = TRUE),
      Median_pre_span_days = median(pre_followup_span_days, na.rm = TRUE),
      IQR_pre_span_days = IQR(pre_followup_span_days, na.rm = TRUE)
    )
  
  patient_summary <- patient_timing %>%
    summarise(
      N_patients = n(),
      Patients_with_any_pre = sum(n_pre_scans_patient >= 1, na.rm = TRUE),
      Patients_with_2plus_pre = sum(n_pre_scans_patient >= 2, na.rm = TRUE),
      Median_closest_pre_day_abs = median(closest_pre_days_to_tp_abs_patient, na.rm = TRUE),
      IQR_closest_pre_day_abs = IQR(closest_pre_days_to_tp_abs_patient, na.rm = TRUE),
      Median_earliest_pre_day_abs = median(earliest_pre_days_to_tp_abs_patient, na.rm = TRUE),
      IQR_earliest_pre_day_abs = IQR(earliest_pre_days_to_tp_abs_patient, na.rm = TRUE),
      Median_pre_span_days = median(pre_followup_span_days_patient, na.rm = TRUE),
      IQR_pre_span_days = IQR(pre_followup_span_days_patient, na.rm = TRUE)
    )
  
  list(
    eye_timing = eye_timing,
    patient_timing = patient_timing,
    eye_count_table = eye_count_table,
    patient_count_table = patient_count_table,
    eye_summary = eye_summary,
    patient_summary = patient_summary
  )
}


############################################################
# 6. Pre-tail restriction sensitivity
############################################################

get_pre_cutoff_days <- function(df, retain_percent) {
  pre_days_abs <- df %>%
    filter(Subtype == "RRMS", !is.na(daysafterTP), daysafterTP < 0) %>%
    pull(daysafterTP) %>%
    abs()
  
  if (length(pre_days_abs) == 0) {
    stop("No pre-aHSCT scans found in RRMS data.")
  }
  
  if (retain_percent == 100) {
    max(pre_days_abs, na.rm = TRUE)
  } else {
    as.numeric(quantile(pre_days_abs, probs = retain_percent / 100, na.rm = TRUE, type = 7))
  }
}

restrict_pre_by_retention <- function(df, retain_percent) {
  cutoff_abs_days <- get_pre_cutoff_days(df, retain_percent)
  
  df_restricted <- df %>%
    filter(
      Subtype == "RRMS",
      daysafterTP >= 0 |
        (daysafterTP < 0 & abs(daysafterTP) <= cutoff_abs_days)
    )
  
  attr(df_restricted, "retain_percent") <- retain_percent
  attr(df_restricted, "cutoff_abs_days") <- cutoff_abs_days
  
  df_restricted
}

run_pre_tail_restriction_models <- function(df, retention_levels) {
  bind_rows(
    lapply(retention_levels, function(pct) {
      df_pct <- restrict_pre_by_retention(df, pct)
      cutoff_abs_days <- attr(df_pct, "cutoff_abs_days")
      
      run_all_rrms_models(
        data = df_pct,
        analysis_label = paste0("Pre-tail restriction: retain ", pct, "% of pre-aHSCT scans"),
        max_pre_days_allowed = cutoff_abs_days,
        pre_retention_percent = pct
      ) %>%
        mutate(
          Pre_cutoff_day = -cutoff_abs_days,
          .before = 1
        )
    })
  )
}

describe_pre_retention_dataset <- function(df, retain_percent) {
  df_rrms <- restrict_pre_by_retention(df, retain_percent)
  cutoff_abs_days <- attr(df_rrms, "cutoff_abs_days")
  
  n_pre_rows_full <- df %>%
    filter(Subtype == "RRMS", !is.na(daysafterTP), daysafterTP < 0) %>%
    nrow()
  
  n_pre_rows_retained <- df_rrms %>%
    filter(!is.na(daysafterTP), daysafterTP < 0) %>%
    nrow()
  
  eye_summary <- df_rrms %>%
    group_by(Patient, side) %>%
    summarise(
      n_pre = sum(daysafterTP < 0, na.rm = TRUE),
      n_post = sum(daysafterTP >= 0, na.rm = TRUE),
      earliest_pre_day = ifelse(any(daysafterTP < 0), min(daysafterTP[daysafterTP < 0], na.rm = TRUE), NA_real_),
      latest_pre_day = ifelse(any(daysafterTP < 0), max(daysafterTP[daysafterTP < 0], na.rm = TRUE), NA_real_),
      latest_post_day = ifelse(any(daysafterTP >= 0), max(daysafterTP[daysafterTP >= 0], na.rm = TRUE), NA_real_),
      .groups = "drop"
    )
  
  tibble(
    Pre_retention_percent = retain_percent,
    Pre_cutoff_day = -cutoff_abs_days,
    Pre_interval_label = paste0("[", round(-cutoff_abs_days, 1), ", 0] days"),
    N_patients = n_distinct(df_rrms$Patient),
    N_eyes = n_distinct(make_eye_id(df_rrms$Patient, df_rrms$side)),
    N_rows = nrow(df_rrms),
    N_pre_rows_retained = n_pre_rows_retained,
    Pre_rows_retained_pct_actual = 100 * n_pre_rows_retained / n_pre_rows_full,
    Mean_pre_measurements_per_eye = mean(eye_summary$n_pre, na.rm = TRUE),
    Median_pre_measurements_per_eye = median(eye_summary$n_pre, na.rm = TRUE),
    Mean_post_measurements_per_eye = mean(eye_summary$n_post, na.rm = TRUE),
    Median_post_measurements_per_eye = median(eye_summary$n_post, na.rm = TRUE),
    Earliest_pre_day_kept = min(eye_summary$earliest_pre_day, na.rm = TRUE),
    Latest_pre_day_kept = max(eye_summary$latest_pre_day, na.rm = TRUE),
    Median_latest_pre_day_kept = median(eye_summary$latest_pre_day, na.rm = TRUE),
    Median_latest_post_day = median(eye_summary$latest_post_day, na.rm = TRUE)
  )
}

make_pre_non_na_table <- function(df, retain_percent) {
  df_rrms <- restrict_pre_by_retention(df, retain_percent)
  cutoff_abs_days <- attr(df_rrms, "cutoff_abs_days")
  df_pre <- df_rrms %>% filter(Subtype == "RRMS", !is.na(daysafterTP), daysafterTP < 0)
  
  tibble(
    Pre_retention_percent = retain_percent,
    Interval = paste0("[", round(-cutoff_abs_days, 1), ", 0] days"),
    Pre_cutoff_day = -cutoff_abs_days,
    N_pre_rows_total = nrow(df_pre),
    N_pre_rows_GCIPL_nonNA = sum(!is.na(df_pre$GCIPL)),
    N_pre_rows_RNFLG_nonNA = sum(!is.na(df_pre$RNFLG))
  )
}


############################################################
# 7. Timing covariate sensitivity
############################################################

build_eye_level_timing_covariates <- function(df) {
  make_pre_timing_descriptors(df) %>%
    select(
      Patient,
      side,
      n_pre_scans,
      closest_pre_days_to_tp_abs,
      earliest_pre_days_to_tp_abs,
      pre_followup_span_days
    )
}

fit_model_pair <- function(full_formula, reduced_formula, data) {
  full_reml <- lmer(full_formula, data = data, REML = TRUE, na.action = na.exclude)
  reduced_reml <- lmer(reduced_formula, data = data, REML = TRUE, na.action = na.exclude)
  full_ml <- lmer(full_formula, data = data, REML = FALSE, na.action = na.exclude)
  reduced_ml <- lmer(reduced_formula, data = data, REML = FALSE, na.action = na.exclude)
  
  list(
    full_reml = full_reml,
    reduced_reml = reduced_reml,
    full_ml = full_ml,
    reduced_ml = reduced_ml,
    lrt = anova(reduced_ml, full_ml)
  )
}

extract_prepost_diff <- function(model, sd_days) {
  fe <- fixef(model)
  V <- vcov(model)
  int_name <- "daysafterTP_scaled:Transplant_StatusPre"
  
  if (!(int_name %in% names(fe))) {
    stop("Could not find interaction term: ", int_name)
  }
  
  beta_scaled <- -unname(fe[int_name])
  se_scaled <- sqrt(V[int_name, int_name])
  conversion <- 365 / sd_days
  
  tibble(
    beta = beta_scaled * conversion,
    se = se_scaled * conversion,
    ci_low = (beta_scaled - 1.96 * se_scaled) * conversion,
    ci_high = (beta_scaled + 1.96 * se_scaled) * conversion
  )
}

run_timing_covariate_sensitivity <- function(df, outcome, timing_var, timing_label, sd_days) {
  df_full <- df %>%
    filter(Subtype == "RRMS", !is.na(.data[[outcome]]))
  
  base_full_formula <- as.formula(
    paste0(
      outcome,
      " ~ daysafterTP_scaled * Transplant_Status + ",
      "Gender + Age_at_transplantation_scaled + (1 | Patient:side)"
    )
  )
  
  base_reduced_formula <- as.formula(
    paste0(
      outcome,
      " ~ daysafterTP_scaled + Transplant_Status + ",
      "Gender + Age_at_transplantation_scaled + (1 | Patient:side)"
    )
  )
  
  fit_original <- fit_model_pair(base_full_formula, base_reduced_formula, df_full)
  original_diff <- extract_prepost_diff(fit_original$full_reml, sd_days)
  
  df_var <- df %>%
    filter(
      Subtype == "RRMS",
      !is.na(.data[[outcome]]),
      !is.na(.data[[timing_var]])
    )
  
  fit_base_subset <- fit_model_pair(base_full_formula, base_reduced_formula, df_var)
  subset_base_diff <- extract_prepost_diff(fit_base_subset$full_reml, sd_days)
  
  plus_main_full_formula <- as.formula(
    paste0(
      outcome,
      " ~ daysafterTP_scaled * Transplant_Status + ",
      "Gender + Age_at_transplantation_scaled + ",
      timing_var,
      " + (1 | Patient:side)"
    )
  )
  
  plus_main_reduced_formula <- as.formula(
    paste0(
      outcome,
      " ~ daysafterTP_scaled + Transplant_Status + ",
      "Gender + Age_at_transplantation_scaled + ",
      timing_var,
      " + (1 | Patient:side)"
    )
  )
  
  fit_plus_main <- fit_model_pair(plus_main_full_formula, plus_main_reduced_formula, df_var)
  plus_main_diff <- extract_prepost_diff(fit_plus_main$full_reml, sd_days)
  
  plus_interaction_full_formula <- as.formula(
    paste0(
      outcome,
      " ~ daysafterTP_scaled * Transplant_Status + ",
      "Gender + Age_at_transplantation_scaled + ",
      timing_var,
      " + daysafterTP_scaled:", timing_var,
      " + (1 | Patient:side)"
    )
  )
  
  plus_interaction_reduced_formula <- as.formula(
    paste0(
      outcome,
      " ~ daysafterTP_scaled + Transplant_Status + ",
      "Gender + Age_at_transplantation_scaled + ",
      timing_var,
      " + daysafterTP_scaled:", timing_var,
      " + (1 | Patient:side)"
    )
  )
  
  fit_plus_interaction <- fit_model_pair(
    plus_interaction_full_formula,
    plus_interaction_reduced_formula,
    df_var
  )
  plus_interaction_diff <- extract_prepost_diff(fit_plus_interaction$full_reml, sd_days)
  
  lrt_base_vs_plus_main <- anova(fit_base_subset$full_ml, fit_plus_main$full_ml)
  lrt_plus_main_vs_plus_interaction <- anova(fit_plus_main$full_ml, fit_plus_interaction$full_ml)
  lrt_base_vs_plus_interaction <- anova(fit_base_subset$full_ml, fit_plus_interaction$full_ml)
  
  tibble(
    Variable = outcome,
    Layer = clean_layer_name(outcome),
    Timing_variable = timing_var,
    Timing_label = timing_label,
    N_rows = nrow(df_var),
    N_patients = n_distinct(df_var$Patient),
    N_eyes = n_distinct(make_eye_id(df_var$Patient, df_var$side)),
    SlopeDiff_original_full_um_per_year = original_diff$beta,
    SE_original_full_um_per_year = original_diff$se,
    CI95_low_original_full = original_diff$ci_low,
    CI95_high_original_full = original_diff$ci_high,
    P_prepost_diff_original_full = fit_original$lrt$`Pr(>Chisq)`[2],
    SlopeDiff_subset_base_um_per_year = subset_base_diff$beta,
    SE_subset_base_um_per_year = subset_base_diff$se,
    CI95_low_subset_base = subset_base_diff$ci_low,
    CI95_high_subset_base = subset_base_diff$ci_high,
    P_prepost_diff_subset_base = fit_base_subset$lrt$`Pr(>Chisq)`[2],
    SlopeDiff_plus_main_um_per_year = plus_main_diff$beta,
    SE_plus_main_um_per_year = plus_main_diff$se,
    CI95_low_plus_main = plus_main_diff$ci_low,
    CI95_high_plus_main = plus_main_diff$ci_high,
    P_prepost_diff_plus_main = fit_plus_main$lrt$`Pr(>Chisq)`[2],
    SlopeDiff_plus_interaction_um_per_year = plus_interaction_diff$beta,
    SE_plus_interaction_um_per_year = plus_interaction_diff$se,
    CI95_low_plus_interaction = plus_interaction_diff$ci_low,
    CI95_high_plus_interaction = plus_interaction_diff$ci_high,
    P_prepost_diff_plus_interaction = fit_plus_interaction$lrt$`Pr(>Chisq)`[2],
    Attenuation_pct_subset_base_to_plus_main =
      100 * (plus_main_diff$beta - subset_base_diff$beta) / subset_base_diff$beta,
    Attenuation_pct_subset_base_to_plus_interaction =
      100 * (plus_interaction_diff$beta - subset_base_diff$beta) / subset_base_diff$beta,
    LRT_p_subset_base_vs_plus_main = lrt_base_vs_plus_main$`Pr(>Chisq)`[2],
    LRT_p_plus_main_vs_plus_interaction = lrt_plus_main_vs_plus_interaction$`Pr(>Chisq)`[2],
    LRT_p_subset_base_vs_plus_interaction = lrt_base_vs_plus_interaction$`Pr(>Chisq)`[2],
    AIC_subset_base = AIC(fit_base_subset$full_ml),
    AIC_plus_main = AIC(fit_plus_main$full_ml),
    AIC_plus_interaction = AIC(fit_plus_interaction$full_ml),
    BIC_subset_base = BIC(fit_base_subset$full_ml),
    BIC_plus_main = BIC(fit_plus_main$full_ml),
    BIC_plus_interaction = BIC(fit_plus_interaction$full_ml)
  )
}

run_all_timing_sensitivity <- function(df) {
  timing_vars_to_test <- tribble(
    ~timing_var,                   ~timing_label,
    "closest_pre_days_to_tp_abs",  "Closest pre scan to transplant (days)",
    "earliest_pre_days_to_tp_abs", "Earliest pre scan to transplant (days)",
    "pre_followup_span_days",      "Pre-aHSCT follow-up span (days)",
    "n_pre_scans",                 "Number of pre-aHSCT scans"
  )
  
  bind_rows(
    lapply(variables_of_interest, function(v) {
      bind_rows(
        lapply(seq_len(nrow(timing_vars_to_test)), function(i) {
          run_timing_covariate_sensitivity(
            df = df,
            outcome = v,
            timing_var = timing_vars_to_test$timing_var[i],
            timing_label = timing_vars_to_test$timing_label[i],
            sd_days = sd_daysafterTP_full
          )
        })
      )
    })
  )
}


############################################################
# 8. Recent-pre-scan subset sensitivity
############################################################

run_recent_pre_scan_subset <- function(df, max_days_before_tp = 180) {
  eye_timing <- make_pre_timing_descriptors(df)
  
  eligible_eyes <- eye_timing %>%
    filter(
      !is.na(closest_pre_days_to_tp_abs),
      closest_pre_days_to_tp_abs <= max_days_before_tp
    )
  
  df_recent <- df %>%
    filter(Subtype == "RRMS") %>%
    semi_join(eligible_eyes, by = c("Patient", "side"))
  
  subset_summary <- tibble(
    Analysis = paste0("RRMS eyes with >=1 pre-aHSCT scan within ", max_days_before_tp, " days"),
    N_patients = n_distinct(df_recent$Patient),
    N_eyes = n_distinct(make_eye_id(df_recent$Patient, df_recent$side)),
    N_rows = nrow(df_recent),
    N_patients_pre = n_distinct(df_recent$Patient[df_recent$daysafterTP < 0]),
    N_patients_post = n_distinct(df_recent$Patient[df_recent$daysafterTP >= 0]),
    N_eyes_pre = n_distinct(make_eye_id(df_recent$Patient[df_recent$daysafterTP < 0], df_recent$side[df_recent$daysafterTP < 0])),
    N_eyes_post = n_distinct(make_eye_id(df_recent$Patient[df_recent$daysafterTP >= 0], df_recent$side[df_recent$daysafterTP >= 0])),
    N_rows_GCIPL_nonNA_pre = sum(df_recent$daysafterTP < 0 & !is.na(df_recent$GCIPL), na.rm = TRUE),
    N_rows_GCIPL_nonNA_post = sum(df_recent$daysafterTP >= 0 & !is.na(df_recent$GCIPL), na.rm = TRUE),
    N_rows_RNFLG_nonNA_pre = sum(df_recent$daysafterTP < 0 & !is.na(df_recent$RNFLG), na.rm = TRUE),
    N_rows_RNFLG_nonNA_post = sum(df_recent$daysafterTP >= 0 & !is.na(df_recent$RNFLG), na.rm = TRUE)
  )
  
  subset_results <- run_all_rrms_models(
    data = df_recent,
    analysis_label = paste0("RRMS eyes with >=1 pre-aHSCT scan within ", max_days_before_tp, " days")
  )
  
  list(
    data = df_recent,
    summary = subset_summary,
    results = subset_results
  )
}


############################################################
# 9. Outlier and leave-one-eye-out sensitivity
############################################################

get_model_residual_table <- function(fit_obj, outcome, cutoff = 3) {
  df_model <- fit_obj$data
  resid_raw <- resid(fit_obj$full)
  resid_std <- resid_raw / sigma(fit_obj$full)
  
  if (length(resid_std) != nrow(df_model)) {
    stop("Residual length does not match modeled rows for outcome: ", outcome)
  }
  
  df_model %>%
    mutate(
      Outcome = outcome,
      eye_id = make_eye_id(Patient, side),
      residual_raw = resid_raw,
      residual_std = resid_std,
      abs_residual_std = abs(resid_std),
      outlier_flag = abs_residual_std > cutoff,
      Period = if_else(daysafterTP < 0, "Pre", "Post")
    )
}

run_outlier_sensitivity_one <- function(data, outcome, cutoff = 3) {
  fit_full_reml_only <- fit_rrms_prepost_model(data, outcome, reml = TRUE)
  fit_full <- fit_rrms_prepost_model_estimate_and_lrt(data, outcome)
  
  full_summary <- extract_rrms_prepost_summary(
    fit_obj = fit_full,
    outcome = outcome,
    sd_days = sd_daysafterTP_full,
    analysis_label = paste0("Full dataset (0% excluded); |standardized residual| <= ", cutoff)
  )
  
  resid_tbl <- get_model_residual_table(fit_full_reml_only, outcome, cutoff = cutoff)
  
  df_clean <- resid_tbl %>%
    filter(!outlier_flag) %>%
    select(all_of(names(fit_full$data)))
  
  fit_clean <- fit_rrms_prepost_model_estimate_and_lrt(df_clean, outcome)
  
  clean_summary <- extract_rrms_prepost_summary(
    fit_obj = fit_clean,
    outcome = outcome,
    sd_days = sd_daysafterTP_full,
    analysis_label = paste0("Outliers excluded; |standardized residual| > ", cutoff)
  )
  
  n_modeled_rows <- nrow(resid_tbl)
  n_outliers <- sum(resid_tbl$outlier_flag, na.rm = TRUE)
  pct_outliers <- 100 * n_outliers / n_modeled_rows
  
  original_diff <- full_summary$Difference_year_Post_minus_Pre
  cleaned_diff <- clean_summary$Difference_year_Post_minus_Pre
  pct_change_diff <- ifelse(
    is.na(original_diff) || original_diff == 0,
    NA_real_,
    100 * (cleaned_diff - original_diff) / original_diff
  )
  
  summary_table <- tibble(
    Variable = outcome,
    Layer = clean_layer_name(outcome),
    Outlier_cutoff = cutoff,
    N_modeled_rows = n_modeled_rows,
    N_outlier_observations = n_outliers,
    Pct_outlier_observations = pct_outliers,
    N_patients_affected = n_distinct(resid_tbl$Patient[resid_tbl$outlier_flag]),
    N_eyes_affected = n_distinct(resid_tbl$eye_id[resid_tbl$outlier_flag]),
    N_outliers_pre = sum(resid_tbl$outlier_flag & resid_tbl$Period == "Pre", na.rm = TRUE),
    N_outliers_post = sum(resid_tbl$outlier_flag & resid_tbl$Period == "Post", na.rm = TRUE),
    Original_diff_um_per_year = original_diff,
    Original_CI95_low = full_summary$Diff_CI95_low,
    Original_CI95_high = full_summary$Diff_CI95_high,
    Original_p = full_summary$P_Value_LRT,
    Cleaned_diff_um_per_year = cleaned_diff,
    Cleaned_CI95_low = clean_summary$Diff_CI95_low,
    Cleaned_CI95_high = clean_summary$Diff_CI95_high,
    Cleaned_p = clean_summary$P_Value_LRT,
    Percent_change_in_diff = pct_change_diff
  )
  
  long_results <- bind_rows(
    full_summary %>%
      mutate(
        Outlier_cutoff = cutoff,
        N_outlier_observations = 0L,
        Pct_outlier_observations = 0
      ),
    clean_summary %>%
      mutate(
        Outlier_cutoff = cutoff,
        N_outlier_observations = n_outliers,
        Pct_outlier_observations = pct_outliers
      )
  )
  
  list(
    residual_table = resid_tbl,
    long_results = long_results,
    summary_table = summary_table
  )
}

run_outlier_sensitivity_all <- function(data, cutoff) {
  outlier_results_list <- lapply(
    variables_of_interest,
    function(v) run_outlier_sensitivity_one(data = data, outcome = v, cutoff = cutoff)
  )
  names(outlier_results_list) <- variables_of_interest
  
  list(
    residuals = bind_rows(lapply(outlier_results_list, function(x) x$residual_table)),
    long_results = bind_rows(lapply(outlier_results_list, function(x) x$long_results)),
    summary = bind_rows(lapply(outlier_results_list, function(x) x$summary_table))
  )
}

run_leave_one_eye_out_one <- function(data, outcome) {
  fit_full <- fit_rrms_prepost_model_estimate_and_lrt(data, outcome)
  
  full_summary <- extract_rrms_prepost_summary(
    fit_obj = fit_full,
    outcome = outcome,
    sd_days = sd_daysafterTP_full,
    analysis_label = "Full dataset (0% excluded)"
  )
  
  df_model <- fit_full$data %>% mutate(eye_id = make_eye_id(Patient, side))
  eye_ids <- unique(df_model$eye_id)
  
  loo_estimates <- bind_rows(
    lapply(eye_ids, function(eid) {
      df_loo <- df_model %>%
        filter(eye_id != eid) %>%
        select(all_of(names(fit_full$data)))
      
      fit_loo <- fit_rrms_prepost_model_estimate_and_lrt(df_loo, outcome)
      loo_summary <- extract_rrms_prepost_summary(
        fit_obj = fit_loo,
        outcome = outcome,
        sd_days = sd_daysafterTP_full,
        analysis_label = paste0("Leave out eye: ", eid)
      )
      
      tibble(
        Variable = outcome,
        Layer = clean_layer_name(outcome),
        eye_id_left_out = as.character(eid),
        Estimate = loo_summary$Difference_year_Post_minus_Pre,
        CI_low = loo_summary$Diff_CI95_low,
        CI_high = loo_summary$Diff_CI95_high,
        P_value = loo_summary$P_Value_LRT
      )
    })
  )
  
  original_estimate <- full_summary$Difference_year_Post_minus_Pre
  
  loo_summary_table <- loo_estimates %>%
    summarise(
      Variable = outcome,
      Layer = clean_layer_name(outcome),
      Original_diff_um_per_year = original_estimate,
      N_leave_one_eye_out_models = n(),
      Min_LOEO_diff = min(Estimate, na.rm = TRUE),
      Median_LOEO_diff = median(Estimate, na.rm = TRUE),
      Max_LOEO_diff = max(Estimate, na.rm = TRUE),
      Max_abs_change_from_original = max(abs(Estimate - original_estimate), na.rm = TRUE),
      Any_sign_reversal = ifelse(
        sign(min(Estimate, na.rm = TRUE)) != sign(max(Estimate, na.rm = TRUE)),
        "Yes", "No"
      ),
      N_LOEO_p_lt_0_05 = sum(P_value < 0.05, na.rm = TRUE),
      N_LOEO_p_ge_0_05 = sum(P_value >= 0.05, na.rm = TRUE),
      .groups = "drop"
    )
  
  list(
    estimates = loo_estimates,
    summary = loo_summary_table
  )
}

run_leave_one_eye_out_all <- function(data) {
  loeo_results_list <- lapply(
    variables_of_interest,
    function(v) run_leave_one_eye_out_one(data = data, outcome = v)
  )
  names(loeo_results_list) <- variables_of_interest
  
  list(
    estimates = bind_rows(lapply(loeo_results_list, function(x) x$estimates)),
    summary = bind_rows(lapply(loeo_results_list, function(x) x$summary))
  )
}


############################################################
# 10. Plotting functions
############################################################

make_pre_tail_forest_plot <- function(results, out_dir) {
  forest_df <- results %>%
    filter(
      Variable %in% key_plot_layers,
      Analysis %in% c(
        "Original full RRMS analysis",
        "Pre-tail restriction: retain 90% of pre-aHSCT scans",
        "Pre-tail restriction: retain 80% of pre-aHSCT scans"
      )
    ) %>%
    mutate(
      Layer = factor(clean_layer_name(Variable), levels = plot_layer_order),
      Dataset = case_when(
        Analysis == "Original full RRMS analysis" ~ "Full dataset",
        Analysis == "Pre-tail restriction: retain 90% of pre-aHSCT scans" ~ "90% retained",
        Analysis == "Pre-tail restriction: retain 80% of pre-aHSCT scans" ~ "80% retained"
      ),
      Dataset = factor(Dataset, levels = rev(c("Full dataset", "90% retained", "80% retained"))),
      Estimate = Difference_year_Post_minus_Pre,
      CI_low = Diff_CI95_low,
      CI_high = Diff_CI95_high,
      P_value = P_Value_LRT,
      Sig = if_else(P_value < 0.05, "p < 0.05", "p >= 0.05"),
      p_label = format_p(P_value)
    ) %>%
    arrange(Layer, Dataset)
  
  make_layer_plot <- function(layer_name, show_legend = FALSE) {
    df_layer <- forest_df %>% filter(Layer == layer_name)
    x_span <- max(df_layer$CI_high, na.rm = TRUE) - min(df_layer$CI_low, na.rm = TRUE)
    if (is.na(x_span) || x_span == 0) x_span <- 1
    x_right <- max(df_layer$CI_high, na.rm = TRUE) + 0.10 * x_span
    
    ggplot(df_layer, aes(x = Estimate, y = Dataset)) +
      geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5, color = "black") +
      geom_errorbarh(aes(xmin = CI_low, xmax = CI_high, color = Sig), height = 0.18, linewidth = 0.8) +
      geom_point(aes(color = Sig), size = 2.8) +
      geom_text(aes(x = x_right, label = p_label), hjust = 0, size = 3.2, color = "black") +
      scale_color_manual(values = c("p < 0.05" = "#1b9e69", "p >= 0.05" = "grey35")) +
      coord_cartesian(clip = "off") +
      labs(title = layer_name, x = "Post-pre slope difference (µm/year)", y = NULL) +
      plot_theme_clean(base_size = 11) +
      theme(
        legend.position = if (show_legend) "top" else "none",
        plot.margin = margin(10, 60, 10, 8)
      )
  }
  
  plots <- lapply(plot_layer_order, function(layer) make_layer_plot(layer, show_legend = TRUE))
  
  combined <- plot_grid(
    plots[[1]], plots[[2]],
    plots[[3]], plots[[4]],
    plots[[5]], NULL,
    ncol = 2,
    align = "hv",
    axis = "tblr",
    rel_heights = c(1, 1, 1.12),
    labels = c("a", "b", "c", "d", "e", ""),
    label_size = 14,
    label_fontface = "bold",
    label_x = 0.02,
    label_y = 0.98,
    hjust = 0,
    vjust = 1
  )
  
  save_plot_multi(
    plot_obj = combined,
    filename_stem = "supp_pre_tail_restriction_forest",
    out_dir = out_dir,
    width = 13,
    height = 12.5
  )
  
  combined
}

make_timing_covariate_plots <- function(timing_results, out_dir) {
  timing_order <- c(
    "Closest pre scan to transplant (days)",
    "Earliest pre scan to transplant (days)",
    "Number of pre-aHSCT scans"
  )
  
  df_plot <- timing_results %>%
    filter(Variable %in% key_plot_layers, Timing_label %in% timing_order) %>%
    mutate(
      Layer = factor(clean_layer_name(Variable), levels = plot_layer_order),
      Timing_label = factor(Timing_label, levels = rev(timing_order))
    )
  
  panel_a_df <- df_plot %>%
    mutate(Sig = if_else(LRT_p_subset_base_vs_plus_main < 0.05, "p < 0.05", "p >= 0.05"))
  
  panel_a <- ggplot(panel_a_df, aes(x = LRT_p_subset_base_vs_plus_main, y = Timing_label)) +
    geom_vline(xintercept = 0.05, linetype = "dashed", linewidth = 0.5, color = "black") +
    geom_segment(aes(x = 0.05, xend = LRT_p_subset_base_vs_plus_main, yend = Timing_label), linewidth = 0.5, color = "grey75") +
    geom_point(aes(fill = Sig), shape = 21, size = 2.8, color = "black", stroke = 0.5) +
    facet_wrap(~ Layer, ncol = 2) +
    scale_x_reverse(
      limits = c(1, 0),
      breaks = c(1, 0.75, 0.5, 0.25, 0.05),
      labels = label_number(accuracy = 0.001, trim = TRUE)
    ) +
    scale_fill_manual(values = c("p < 0.05" = "#1b9e69", "p >= 0.05" = "white")) +
    labs(x = "Likelihood-ratio test p-value for adding timing covariate", y = NULL, fill = NULL) +
    plot_theme_clean(base_size = 11) +
    theme(
      strip.text = element_text(face = "bold", size = 11),
      legend.position = "top",
      plot.margin = margin(8, 8, 8, 8)
    )
  
  panel_b_original <- df_plot %>%
    group_by(Layer) %>%
    summarise(
      Model = "Unadjusted model",
      Estimate = first(SlopeDiff_original_full_um_per_year),
      CI_low = first(CI95_low_original_full),
      CI_high = first(CI95_high_original_full),
      P_value = first(P_prepost_diff_original_full),
      .groups = "drop"
    )
  
  panel_b_timing <- df_plot %>%
    transmute(
      Layer,
      Model = case_when(
        as.character(Timing_label) == "Closest pre scan to transplant (days)" ~ "Closest pre scan timing",
        as.character(Timing_label) == "Earliest pre scan to transplant (days)" ~ "Earliest pre scan timing",
        as.character(Timing_label) == "Number of pre-aHSCT scans" ~ "Number of pre scans",
        TRUE ~ as.character(Timing_label)
      ),
      Estimate = SlopeDiff_plus_main_um_per_year,
      CI_low = CI95_low_plus_main,
      CI_high = CI95_high_plus_main,
      P_value = P_prepost_diff_plus_main
    )
  
  panel_b_df <- bind_rows(panel_b_original, panel_b_timing) %>%
    mutate(
      Layer = factor(as.character(Layer), levels = plot_layer_order),
      Model = factor(
        Model,
        levels = rev(c(
          "Unadjusted model",
          "Closest pre scan timing",
          "Earliest pre scan timing",
          "Number of pre scans"
        ))
      ),
      Sig = if_else(P_value < 0.05, "p < 0.05", "p >= 0.05"),
      p_label = format_p(P_value)
    ) %>%
    filter(!is.na(Model))
  
  make_panel_b_layer <- function(layer_name, show_legend = FALSE) {
    df_layer <- panel_b_df %>% filter(as.character(Layer) == layer_name)
    x_span <- max(df_layer$CI_high, na.rm = TRUE) - min(df_layer$CI_low, na.rm = TRUE)
    if (is.na(x_span) || x_span == 0) x_span <- 1
    x_right <- max(df_layer$CI_high, na.rm = TRUE) + 0.12 * x_span
    
    ggplot(df_layer, aes(x = Estimate, y = Model)) +
      geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5, color = "black") +
      geom_errorbarh(aes(xmin = CI_low, xmax = CI_high, color = Sig), height = 0.18, linewidth = 0.8) +
      geom_point(aes(color = Sig), size = 2.8) +
      geom_text(aes(x = x_right, label = p_label), hjust = 0, size = 3.2, color = "black") +
      scale_color_manual(values = c("p < 0.05" = "#1b9e69", "p >= 0.05" = "grey35")) +
      coord_cartesian(clip = "off") +
      labs(title = layer_name, x = "Post-pre slope difference (µm/year)", y = NULL) +
      plot_theme_clean(base_size = 11) +
      theme(
        legend.position = if (show_legend) "top" else "none",
        plot.margin = margin(12, 60, 12, 8)
      )
  }
  
  panel_b_plots <- lapply(plot_layer_order, function(layer) make_panel_b_layer(layer, show_legend = TRUE))
  
  panel_b <- plot_grid(
    panel_b_plots[[1]], panel_b_plots[[2]],
    panel_b_plots[[3]], panel_b_plots[[4]],
    panel_b_plots[[5]], NULL,
    ncol = 2,
    align = "hv",
    axis = "tblr",
    rel_heights = c(1, 1, 1.15),
    labels = c("a", "b", "c", "d", "e", ""),
    label_size = 14,
    label_fontface = "bold",
    label_x = 0.02,
    label_y = 0.98,
    hjust = 0,
    vjust = 1
  )
  
  save_plot_multi(
    plot_obj = panel_a,
    filename_stem = "supp_preTP_timing_panelA_single_LRT",
    out_dir = out_dir,
    width = 12,
    height = 8.5
  )
  
  save_plot_multi(
    plot_obj = panel_b,
    filename_stem = "supp_preTP_timing_panelB_forest_2col",
    out_dir = out_dir,
    width = 13,
    height = 13
  )
  
  list(panel_a = panel_a, panel_b = panel_b)
}


############################################################
# 11. Run complete analysis
############################################################

raw_data <- readxl::read_excel(input_file)
new_data <- prepare_input_data(raw_data)
sd_daysafterTP_full <- sd(new_data$daysafterTP, na.rm = TRUE)

cat("\nData imported and prepared.\n")
cat("Rows:", nrow(new_data), "\n")
cat("RRMS patients:", n_distinct(new_data$Patient[new_data$Subtype == "RRMS"]), "\n")
cat("SD of daysafterTP used for back-conversion:", sd_daysafterTP_full, "\n\n")

# Descriptive summaries
rrms_overall_summary <- make_overall_rrms_summary(new_data)
rrms_layer_nonmissing_summary <- make_layer_nonmissing_summary(new_data)
pre_timing_tables <- make_pre_timing_summary_tables(new_data)

# Main original RRMS pre/post result
rrms_results_full_reference <- run_all_rrms_models(
  data = new_data,
  analysis_label = "Original full RRMS analysis"
)

# Sensitivity 1: eyes with at least 2 pre and 2 post scans
eye_counts_rrms <- make_eye_level_counts(new_data)
eligible_complete_eyes <- eye_counts_rrms %>% filter(n_pre >= 2, n_post >= 2)
rrms_data_complete_eyes <- new_data %>% semi_join(eligible_complete_eyes, by = c("Patient", "side"))

completeness_summary <- tibble(
  Analysis = "Restricted to eyes with >=2 pre and >=2 post measurements",
  N_patients = n_distinct(rrms_data_complete_eyes$Patient[rrms_data_complete_eyes$Subtype == "RRMS"]),
  N_eyes = n_distinct(make_eye_id(
    rrms_data_complete_eyes$Patient[rrms_data_complete_eyes$Subtype == "RRMS"],
    rrms_data_complete_eyes$side[rrms_data_complete_eyes$Subtype == "RRMS"]
  )),
  N_rows = nrow(rrms_data_complete_eyes %>% filter(Subtype == "RRMS"))
)

rrms_results_complete_eyes <- run_all_rrms_models(
  data = rrms_data_complete_eyes,
  analysis_label = "Restricted to eyes with >=2 pre and >=2 post measurements"
)

# Sensitivity 2: progressive pre-tail restriction
rrms_results_pre_retention <- run_pre_tail_restriction_models(new_data, pre_retention_levels)
pre_retention_dataset_summaries <- bind_rows(
  lapply(pre_retention_levels, function(pct) describe_pre_retention_dataset(new_data, pct))
)
pre_non_na_table <- bind_rows(
  lapply(pre_retention_levels, function(pct) make_pre_non_na_table(new_data, pct))
) %>% arrange(desc(Pre_retention_percent))

# Sensitivity 3: at least one pre-aHSCT scan within 180 days
recent180_analysis <- run_recent_pre_scan_subset(new_data, max_days_before_tp = 180)

# Sensitivity 4: timing covariates
rrms_eye_timing_covariates <- build_eye_level_timing_covariates(new_data)
rrms_with_timing <- new_data %>% left_join(rrms_eye_timing_covariates, by = c("Patient", "side"))
timing_sensitivity_results <- run_all_timing_sensitivity(rrms_with_timing)

timing_sensitivity_reviewer_table <- timing_sensitivity_results %>%
  filter(Variable %in% c("RNFLG", "RNFLT", "RNFLPMB", "GCIPL")) %>%
  transmute(
    Variable,
    Layer,
    Timing_label,
    N_patients,
    N_eyes,
    `Original full diff (µm/y)` = round(SlopeDiff_original_full_um_per_year, 3),
    `Original full p` = signif(P_prepost_diff_original_full, 3),
    `Subset base diff (µm/y)` = round(SlopeDiff_subset_base_um_per_year, 3),
    `Subset base p` = signif(P_prepost_diff_subset_base, 3),
    `+ timing main diff (µm/y)` = round(SlopeDiff_plus_main_um_per_year, 3),
    `+ timing main p` = signif(P_prepost_diff_plus_main, 3),
    `+ timing interaction diff (µm/y)` = round(SlopeDiff_plus_interaction_um_per_year, 3),
    `+ timing interaction p` = signif(P_prepost_diff_plus_interaction, 3),
    `LRT subset base vs +timing` = signif(LRT_p_subset_base_vs_plus_main, 3),
    `LRT +timing vs +timing interaction` = signif(LRT_p_plus_main_vs_plus_interaction, 3)
  )

# Sensitivity 5: observation-level residual outlier exclusion
outlier_results <- run_outlier_sensitivity_all(new_data, cutoff = outlier_cutoff_main)
outlier_reviewer_table <- outlier_results$summary %>%
  mutate(across(where(is.numeric), ~ round(., 3))) %>%
  transmute(
    Variable,
    Layer,
    `Rows modeled` = N_modeled_rows,
    `Outlier obs (n)` = N_outlier_observations,
    `Outlier obs (%)` = Pct_outlier_observations,
    `Patients affected` = N_patients_affected,
    `Eyes affected` = N_eyes_affected,
    `Outliers pre` = N_outliers_pre,
    `Outliers post` = N_outliers_post,
    `Original diff (µm/y)` = Original_diff_um_per_year,
    `Original p` = Original_p,
    `Cleaned diff (µm/y)` = Cleaned_diff_um_per_year,
    `Cleaned p` = Cleaned_p,
    `% change in diff` = Percent_change_in_diff
  )

# Sensitivity 6: leave-one-eye-out
loeo_results <- run_leave_one_eye_out_all(new_data)
loeo_summary_table <- loeo_results$summary %>%
  mutate(across(where(is.numeric), ~ round(., 3)))

# Combined result tables
all_rrms_prepost_results <- bind_rows(
  rrms_results_full_reference,
  rrms_results_complete_eyes,
  rrms_results_pre_retention,
  recent180_analysis$results
)

all_rrms_prepost_dataset_summaries <- bind_rows(
  completeness_summary,
  pre_retention_dataset_summaries,
  recent180_analysis$summary
)

cat("\n===== Original full RRMS analysis =====\n")
print(rrms_results_full_reference, width = Inf)

cat("\n===== Pre-tail restriction sensitivity =====\n")
print(rrms_results_pre_retention, width = Inf)

cat("\n===== Timing-covariate sensitivity reviewer table =====\n")
print(timing_sensitivity_reviewer_table, width = Inf)

cat("\n===== Outlier sensitivity reviewer table =====\n")
print(outlier_reviewer_table, width = Inf)

cat("\n===== Leave-one-eye-out summary =====\n")
print(loeo_summary_table, width = Inf)


############################################################
# 12. Figures
############################################################

pre_tail_plot <- make_pre_tail_forest_plot(
  results = all_rrms_prepost_results,
  out_dir = file.path(figure_dir, "pre_tail_restriction")
)

timing_plots <- make_timing_covariate_plots(
  timing_results = timing_sensitivity_results,
  out_dir = file.path(figure_dir, "preTP_timing")
)


############################################################
# 13. Export tables
############################################################

wb <- createWorkbook()

addWorksheet(wb, "overall_summary")
writeData(wb, "overall_summary", rrms_overall_summary)

addWorksheet(wb, "layer_nonmissing")
writeData(wb, "layer_nonmissing", rrms_layer_nonmissing_summary)

addWorksheet(wb, "pre_timing_eye_counts")
writeData(wb, "pre_timing_eye_counts", pre_timing_tables$eye_count_table)

addWorksheet(wb, "pre_timing_patient_counts")
writeData(wb, "pre_timing_patient_counts", pre_timing_tables$patient_count_table)

addWorksheet(wb, "pre_timing_eye_summary")
writeData(wb, "pre_timing_eye_summary", pre_timing_tables$eye_summary)

addWorksheet(wb, "pre_timing_patient_summary")
writeData(wb, "pre_timing_patient_summary", pre_timing_tables$patient_summary)

addWorksheet(wb, "main_prepost_results")
writeData(wb, "main_prepost_results", rrms_results_full_reference)

addWorksheet(wb, "all_prepost_results")
writeData(wb, "all_prepost_results", all_rrms_prepost_results)

addWorksheet(wb, "dataset_summaries")
writeData(wb, "dataset_summaries", all_rrms_prepost_dataset_summaries)

addWorksheet(wb, "pre_retention_summary")
writeData(wb, "pre_retention_summary", pre_retention_dataset_summaries)

addWorksheet(wb, "pre_nonmissing")
writeData(wb, "pre_nonmissing", pre_non_na_table)

addWorksheet(wb, "recent180_summary")
writeData(wb, "recent180_summary", recent180_analysis$summary)

addWorksheet(wb, "recent180_results")
writeData(wb, "recent180_results", recent180_analysis$results)

addWorksheet(wb, "timing_sensitivity")
writeData(wb, "timing_sensitivity", timing_sensitivity_results)

addWorksheet(wb, "timing_reviewer")
writeData(wb, "timing_reviewer", timing_sensitivity_reviewer_table)

addWorksheet(wb, "outlier_long")
writeData(wb, "outlier_long", outlier_results$long_results)

addWorksheet(wb, "outlier_summary")
writeData(wb, "outlier_summary", outlier_results$summary)

addWorksheet(wb, "outlier_reviewer")
writeData(wb, "outlier_reviewer", outlier_reviewer_table)

addWorksheet(wb, "loeo_estimates")
writeData(wb, "loeo_estimates", loeo_results$estimates)

addWorksheet(wb, "loeo_summary")
writeData(wb, "loeo_summary", loeo_summary_table)

saveWorkbook(
  wb,
  file.path(table_dir, "rrms_pre_post_outputs.xlsx"),
  overwrite = TRUE
)

cat("\nAnalysis complete.\n")
cat("Tables saved to: ", file.path(table_dir, "rrms_pre_post_outputs.xlsx"), "\n", sep = "")
cat("Figures saved to: ", figure_dir, "\n", sep = "")






############################################################
# Appendix: RRMS pre/post figure and model statistics
############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(lme4)
  library(lmerTest)
  library(cowplot)
  library(magick)
  library(openxlsx)
})

############################################################
# 1. Output folders
############################################################

prepost_appendix_dir <- file.path(output_dir, "Pre_Post", "figures", "RRMS_prepost_main_figure")
prepost_appendix_table_dir <- file.path(output_dir, "Pre_Post", "tables")

dir.create(prepost_appendix_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(prepost_appendix_table_dir, recursive = TRUE, showWarnings = FALSE)

############################################################
# 2. Layer settings
############################################################

figure_vars <- c("RNFLG", "RNFLT", "RNFLPMB", "GCIPL", "INL")

figure_layer_names <- c(
  "RNFLG"   = "pRNFL-G",
  "RNFLT"   = "pRNFL-T",
  "RNFLPMB" = "pRNFL-PMB",
  "GCIPL"   = "GCIPL",
  "INL"     = "INL"
)

clean_prepost_layer_name <- function(x) {
  dplyr::recode(x, !!!figure_layer_names)
}

############################################################
# 3. Prepare RRMS plotting data
############################################################

rrms_plot_data <- new_data %>%
  filter(Subtype == "RRMS") %>%
  mutate(
    Patient = as.factor(Patient),
    side = as.factor(side),
    Gender = as.factor(Gender),
    Transplant_Status = as.factor(Transplant_Status)
  )

if (!("Post" %in% levels(rrms_plot_data$Transplant_Status))) {
  stop("Transplant_Status must contain level 'Post'.")
}

rrms_plot_data <- rrms_plot_data %>%
  mutate(
    Transplant_Status = relevel(Transplant_Status, ref = "Post")
  )

if (!("daysafterTP_scaled" %in% names(rrms_plot_data))) {
  rrms_plot_data <- rrms_plot_data %>%
    mutate(daysafterTP_scaled = as.numeric(scale(daysafterTP)))
}

if (!("Age_at_transplantation_scaled" %in% names(rrms_plot_data))) {
  rrms_plot_data <- rrms_plot_data %>%
    mutate(Age_at_transplantation_scaled = as.numeric(scale(Age_at_transplantation)))
}

sd_daysafterTP_rrms <- sd(rrms_plot_data$daysafterTP, na.rm = TRUE)

############################################################
# 4. Helper: fit model, extract slopes, LRT statistics
############################################################

fit_rrms_prepost_figure_model <- function(df, outcome) {
  
  df_var <- df %>%
    filter(
      !is.na(.data[[outcome]]),
      !is.na(daysafterTP_scaled),
      !is.na(Transplant_Status),
      !is.na(Gender),
      !is.na(Age_at_transplantation_scaled)
    )
  
  full_formula <- as.formula(
    paste0(
      outcome,
      " ~ daysafterTP_scaled * Transplant_Status + ",
      "Gender + Age_at_transplantation_scaled + ",
      "(1 | Patient:side)"
    )
  )
  
  reduced_formula <- as.formula(
    paste0(
      outcome,
      " ~ daysafterTP_scaled + Transplant_Status + ",
      "Gender + Age_at_transplantation_scaled + ",
      "(1 | Patient:side)"
    )
  )
  
  full_reml <- lmer(
    full_formula,
    data = df_var,
    REML = TRUE,
    na.action = na.exclude
  )
  
  full_ml <- lmer(
    full_formula,
    data = df_var,
    REML = FALSE,
    na.action = na.exclude
  )
  
  reduced_ml <- lmer(
    reduced_formula,
    data = df_var,
    REML = FALSE,
    na.action = na.exclude
  )
  
  lrt <- anova(reduced_ml, full_ml)
  
  list(
    data = df_var,
    full_reml = full_reml,
    full_ml = full_ml,
    reduced_ml = reduced_ml,
    lrt = lrt
  )
}

extract_rrms_prepost_figure_stats <- function(fit_obj, outcome, sd_days) {
  
  model <- fit_obj$full_reml
  fe <- fixef(model)
  V <- vcov(model)
  
  interaction_name <- "daysafterTP_scaled:Transplant_StatusPre"
  
  if (!(interaction_name %in% names(fe))) {
    stop(
      "Could not find interaction term ",
      interaction_name,
      " for outcome ",
      outcome,
      ". Check Transplant_Status factor coding."
    )
  }
  
  beta_post_scaled <- unname(fe["daysafterTP_scaled"])
  beta_pre_scaled <- beta_post_scaled + unname(fe[interaction_name])
  beta_diff_scaled <- -unname(fe[interaction_name]) # post minus pre
  
  se_post_scaled <- sqrt(V["daysafterTP_scaled", "daysafterTP_scaled"])
  se_pre_scaled <- sqrt(
    V["daysafterTP_scaled", "daysafterTP_scaled"] +
      V[interaction_name, interaction_name] +
      2 * V["daysafterTP_scaled", interaction_name]
  )
  se_diff_scaled <- sqrt(V[interaction_name, interaction_name])
  
  slope_post_year <- beta_post_scaled * 365 / sd_days
  slope_pre_year <- beta_pre_scaled * 365 / sd_days
  diff_year <- beta_diff_scaled * 365 / sd_days
  
  se_post_year <- se_post_scaled * 365 / sd_days
  se_pre_year <- se_pre_scaled * 365 / sd_days
  se_diff_year <- se_diff_scaled * 365 / sd_days
  
  lrt <- fit_obj$lrt
  chi_sq <- lrt$Chisq[2]
  df_lrt <- lrt$Df[2]
  p_val <- lrt$`Pr(>Chisq)`[2]
  
  tibble(
    Variable = outcome,
    Layer = clean_prepost_layer_name(outcome),
    N_rows = nrow(fit_obj$data),
    N_patients = n_distinct(fit_obj$data$Patient),
    N_eyes = n_distinct(interaction(fit_obj$data$Patient, fit_obj$data$side)),
    Test = "LMM likelihood-ratio test",
    Compared_effect = "daysafterTP_scaled:Transplant_Status interaction",
    Chi_square = chi_sq,
    df = df_lrt,
    p_value = p_val,
    Pre_slope_um_per_year = slope_pre_year,
    Pre_SE_um_per_year = se_pre_year,
    Post_slope_um_per_year = slope_post_year,
    Post_SE_um_per_year = se_post_year,
    Post_minus_pre_slope_difference_um_per_year = diff_year,
    Difference_SE_um_per_year = se_diff_year,
    Difference_CI95_low = diff_year - 1.96 * se_diff_year,
    Difference_CI95_high = diff_year + 1.96 * se_diff_year,
    Legend_text = paste0(
      clean_prepost_layer_name(outcome),
      ": \u03c7\u00b2(",
      df_lrt,
      ") = ",
      sprintf("%.2f", chi_sq),
      ", ",
      ifelse(
        is.na(p_val),
        "p = NA",
        ifelse(p_val < 0.001, "p < 0.001", paste0("p = ", sprintf("%.3f", p_val)))
      )
    )
  )
}

format_prepost_p <- function(p) {
  ifelse(
    is.na(p),
    "p-value: NA",
    ifelse(p < 0.001, "p-value: <0.001", paste0("p-value: ", sprintf("%.3f", p)))
  )
}

############################################################
# 5. Create single-panel plots and model-statistics table
############################################################

subtype_colors <- c("RRMS" = "#1b9e69")

model_stats_list <- list()
plot_list <- list()

for (var in figure_vars) {
  
  var_dir <- file.path(prepost_appendix_dir, var)
  dir.create(var_dir, recursive = TRUE, showWarnings = FALSE)
  
  fit_obj <- fit_rrms_prepost_figure_model(rrms_plot_data, var)
  df_var <- fit_obj$data
  full_model <- fit_obj$full_reml
  
  stats_var <- extract_rrms_prepost_figure_stats(
    fit_obj = fit_obj,
    outcome = var,
    sd_days = sd_daysafterTP_rrms
  )
  
  model_stats_list[[var]] <- stats_var
  
  fe <- fixef(full_model)
  
  interaction_name <- "daysafterTP_scaled:Transplant_StatusPre"
  
  intercept <- unname(fe["(Intercept)"])
  age_effect <- if ("Age_at_transplantation_scaled" %in% names(fe)) {
    unname(fe["Age_at_transplantation_scaled"])
  } else {
    0
  }
  
  # To mimic the old figure style, the displayed model lines use
  # the model intercept adjusted to the median age-at-transplantation
  # scale value and use back-converted raw-day slopes.
  median_age_scaled <- median(df_var$Age_at_transplantation_scaled, na.rm = TRUE)
  adjusted_intercept <- intercept + age_effect * median_age_scaled
  
  slope_post_raw_day <- unname(fe["daysafterTP_scaled"]) / sd_daysafterTP_rrms
  slope_pre_raw_day <- (
    unname(fe["daysafterTP_scaled"]) +
      unname(fe[interaction_name])
  ) / sd_daysafterTP_rrms
  
  p_text <- format_prepost_p(stats_var$p_value)
  
  line_pre <- tibble(
    x = c(-1250, 0),
    y = adjusted_intercept + slope_pre_raw_day * c(-1250, 0),
    color = "RRMS"
  )
  
  line_post <- tibble(
    x = c(0, 1100),
    y = adjusted_intercept + slope_post_raw_day * c(0, 1100),
    color = "RRMS"
  )
  
  plot_base <- ggplot(
    df_var,
    aes(x = daysafterTP, y = .data[[var]], color = Subtype)
  ) +
    geom_line(
      aes(linetype = ONHistory, group = interaction(Patient, side)),
      alpha = 0.6,
      size = 0.3
    ) +
    geom_point(
      aes(shape = Subtype),
      size = 1.5,
      show.legend = FALSE
    ) +
    geom_vline(
      xintercept = 0,
      color = "grey30",
      linetype = "dashed",
      size = 1.5
    )
  
  plot <- plot_base +
    geom_line(
      data = line_pre,
      aes(x = x, y = y, color = color),
      linetype = "dashed",
      size = 2.5
    ) +
    geom_line(
      data = line_post,
      aes(x = x, y = y, color = color),
      size = 2.5
    ) +
    annotate(
      "text",
      x = 900,
      y = max(df_var[[var]], na.rm = TRUE),
      label = p_text,
      size = 8,
      hjust = 1
    ) +
    scale_x_continuous(
      limits = c(-1250, 1100),
      breaks = c(-1250, -800, -400, 0, 400, 800, 1100),
      minor_breaks = c(-1250, -800, -400, 0, 400, 800, 1100)
    ) +
    scale_color_manual(
      values = subtype_colors,
      name = "Subtype"
    ) +
    scale_linetype_manual(
      values = c("Yes" = "dashed", "No" = "solid"),
      name = "ON History"
    ) +
    labs(
      x = "Days Since Transplantation",
      y = paste(clean_prepost_layer_name(var), "Thickness (\u03bcm)")
    ) +
    theme_minimal(base_size = 22) +
    theme(
      axis.title.x = element_text(size = 22, face = "bold"),
      axis.title.y = element_text(size = 22, face = "bold"),
      axis.text.x = element_text(size = 22),
      axis.text.y = element_text(size = 22),
      legend.title = element_text(size = 22, face = "bold"),
      legend.text = element_text(size = 22),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.line = element_line(color = "black", linewidth = 0.5),
      axis.ticks = element_line(color = "black"),
      axis.ticks.length = unit(0.2, "cm"),
      axis.ticks.x = element_line(size = 0.3),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      legend.position = "right"
    ) +
    guides(
      color = "none",
      shape = "none",
      linetype = "none"
    )
  
  print(plot)
  
  plot_list[[var]] <- plot
  
  ggsave(
    filename = file.path(var_dir, paste0("RRMS_LMM", var, ".png")),
    plot = plot,
    device = "png",
    width = 25,
    height = 15,
    units = "cm",
    dpi = 300
  )
  
  ggsave(
    filename = file.path(var_dir, paste0("RRMS_LMM", var, ".tiff")),
    plot = plot,
    device = "tiff",
    width = 25,
    height = 15,
    units = "cm",
    dpi = 300
  )
  
  ggsave(
    filename = file.path(var_dir, paste0("RRMS_LMM", var, ".svg")),
    plot = plot,
    device = "svg",
    width = 25,
    height = 15,
    units = "cm",
    dpi = 300
  )
  
  ggsave(
    filename = file.path(var_dir, paste0("RRMS_LMM", var, ".pdf")),
    plot = plot,
    device = "pdf",
    width = 25,
    height = 15,
    units = "cm",
    dpi = 300
  )
}

rrms_prepost_figure_stats <- bind_rows(model_stats_list)

cat("\nRRMS pre/post Figure model statistics:\n")
print(rrms_prepost_figure_stats, width = Inf)

cat("\nCopy-paste for figure legend:\n")
cat(paste(rrms_prepost_figure_stats$Legend_text, collapse = "; "))
cat("\n")

openxlsx::write.xlsx(
  rrms_prepost_figure_stats,
  file = file.path(prepost_appendix_table_dir, "rrms_prepost_figure_lrt_statistics.xlsx"),
  overwrite = TRUE
)

############################################################
# 6. Combine saved TIFF panels exactly in the old style
############################################################

file_paths_tiff <- c(
  file.path(prepost_appendix_dir, "RNFLG",   "RRMS_LMMRNFLG.tiff"),
  file.path(prepost_appendix_dir, "RNFLT",   "RRMS_LMMRNFLT.tiff"),
  file.path(prepost_appendix_dir, "RNFLPMB", "RRMS_LMMRNFLPMB.tiff"),
  file.path(prepost_appendix_dir, "GCIPL",   "RRMS_LMMGCIPL.tiff"),
  file.path(prepost_appendix_dir, "INL",     "RRMS_LMMINL.tiff")
)

plot_grobs_tiff <- lapply(file_paths_tiff, function(fp) {
  ggdraw() + draw_image(image_read(fp))
})

labeled_grobs_tiff <- Map(function(plot_obj, label) {
  plot_obj +
    draw_label(
      label,
      x = 0.02,
      y = 1.12,
      hjust = 0,
      vjust = 1,
      size = 26,
      fontface = "bold"
    )
}, plot_grobs_tiff, c("a)", "b)", "c)", "d)", "e)"))

labeled_grobs_tiff <- lapply(labeled_grobs_tiff, function(grob) {
  grob + theme(plot.margin = margin(70, 10, 0, 10))
})

final_combined_tiff <- plot_grid(
  labeled_grobs_tiff[[1]], labeled_grobs_tiff[[2]],
  labeled_grobs_tiff[[3]], labeled_grobs_tiff[[4]],
  labeled_grobs_tiff[[5]],
  ncol = 2
) +
  theme(plot.background = element_rect(fill = "white", color = NA))

print(final_combined_tiff)

ggsave(
  filename = file.path(prepost_appendix_dir, "combined_RRMS_plots_frozen.png"),
  plot = final_combined_tiff,
  width = 50,
  height = 50,
  units = "cm",
  dpi = 600
)

ggsave(
  filename = file.path(prepost_appendix_dir, "combined_RRMS_plots_frozen.tiff"),
  plot = final_combined_tiff,
  width = 50,
  height = 50,
  units = "cm",
  dpi = 600
)

ggsave(
  filename = file.path(prepost_appendix_dir, "combined_RRMS_plots_frozen.pdf"),
  plot = final_combined_tiff,
  width = 50,
  height = 50,
  units = "cm",
  dpi = 600
)

############################################################
# 7. Combine saved SVG panels exactly in the old style
############################################################

file_paths_svg <- c(
  file.path(prepost_appendix_dir, "RNFLG",   "RRMS_LMMRNFLG.svg"),
  file.path(prepost_appendix_dir, "RNFLT",   "RRMS_LMMRNFLT.svg"),
  file.path(prepost_appendix_dir, "RNFLPMB", "RRMS_LMMRNFLPMB.svg"),
  file.path(prepost_appendix_dir, "GCIPL",   "RRMS_LMMGCIPL.svg"),
  file.path(prepost_appendix_dir, "INL",     "RRMS_LMMINL.svg")
)

plot_grobs_svg <- lapply(file_paths_svg, function(fp) {
  ggdraw() + draw_image(image_read(fp))
})

labeled_grobs_svg <- Map(function(plot_obj, label) {
  plot_obj +
    draw_label(
      label,
      x = 0.02,
      y = 1.12,
      hjust = 0,
      vjust = 1,
      size = 26,
      fontface = "bold"
    )
}, plot_grobs_svg, c("a)", "b)", "c)", "d)", "e)"))

labeled_grobs_svg <- lapply(labeled_grobs_svg, function(grob) {
  grob + theme(plot.margin = margin(70, 10, 0, 10))
})

final_combined_svg <- plot_grid(
  labeled_grobs_svg[[1]], labeled_grobs_svg[[2]],
  labeled_grobs_svg[[3]], labeled_grobs_svg[[4]],
  labeled_grobs_svg[[5]],
  ncol = 2
) +
  theme(plot.background = element_rect(fill = "white", color = NA))

ggsave(
  filename = file.path(prepost_appendix_dir, "combined_RRMS_plots_frozen.svg"),
  plot = final_combined_svg,
  width = 50,
  height = 50,
  units = "cm",
  dpi = 600
)

cat("\nRRMS pre/post figure saved to:\n")
cat(prepost_appendix_dir, "\n")
cat("\nRRMS pre/post figure statistics saved to:\n")
cat(file.path(prepost_appendix_table_dir, "rrms_prepost_figure_lrt_statistics.xlsx"), "\n")