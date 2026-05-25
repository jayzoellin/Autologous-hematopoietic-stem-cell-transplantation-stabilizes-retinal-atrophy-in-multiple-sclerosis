###############################################################################
# Analysis module: 01 primary ahsct vs control
# Model notes:
#   - Reported coefficient estimates are taken from REML fits.
#   - Likelihood-ratio tests comparing fixed-effect structures are
#     taken from corresponding ML fits.
############################################################


############################################################
# 1. Settings
############################################################

input_file <- file.path("data", "data.xlsx")

output_dir <- file.path("results", "primary_ahsct_vs_control")
table_dir  <- file.path(output_dir, "tables")
figure_dir <- file.path(output_dir, "figures")

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

oct_vars <- c("pRNFL_G", "pRNFL_T", "pRNFL_PMB", "GCIPL", "INL")

layer_name_map <- c(
  "pRNFL_G"   = "pRNFL-G",
  "pRNFL_T"   = "pRNFL-T",
  "pRNFL_PMB" = "pRNFL-PMB",
  "GCIPL"     = "GCIPL",
  "INL"       = "INL"
)

cohort_label_map <- c(
  "no"  = "Control",
  "yes" = "aHSCT"
)


############################################################
# 2. Packages
############################################################

required_packages <- c(
  "readxl",
  "dplyr",
  "tidyr",
  "tibble",
  "stringr",
  "ggplot2",
  "lme4",
  "lmerTest",
  "MuMIn",
  "openxlsx",
  "cowplot",
  "magick", 
  "svglite"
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
  library(stringr)
  library(ggplot2)
  library(lme4)
  library(lmerTest)
  library(MuMIn)
  library(openxlsx)
  library(cowplot)
  library(magick)
  library(svglite)
})


############################################################
# 3. General helper functions
############################################################

clean_layer_name <- function(x) {
  dplyr::recode(x, !!!layer_name_map)
}

format_p <- function(p, prefix = "p = ") {
  ifelse(
    is.na(p),
    paste0(prefix, "NA"),
    ifelse(p < 0.001, paste0(prefix, "<0.001"), paste0(prefix, sprintf("%.3f", p)))
  )
}

prepare_data <- function(df) {
  df <- df %>%
    mutate(
      DOO   = as.Date(DOO),
      DOOCT = as.Date(DOOCT),
      DOB   = as.Date(DOB),
      DOT   = as.Date(DOT),
      ID    = as.factor(ID),
      Eye   = as.factor(Eye),
      aHSCT = as.factor(aHSCT),
      Sex   = as.factor(Sex)
    )
  
  if ("no" %in% levels(df$aHSCT)) {
    df$aHSCT <- relevel(df$aHSCT, ref = "no")
  }
  
  df
}

add_baseline_for_layer <- function(df, var) {
  baseline_name <- paste0("baseline_", var)
  pct_name      <- paste0("pct_", var)
  
  baseline_df <- df %>%
    filter(!is.na(.data[[var]])) %>%
    group_by(ID, Eye) %>%
    arrange(DOOCT, .by_group = TRUE) %>%
    slice(1) %>%
    ungroup() %>%
    transmute(
      ID,
      Eye,
      !!baseline_name := .data[[var]],
      !!paste0("baseline_date_", var) := DOOCT
    )
  
  df %>%
    left_join(baseline_df, by = c("ID", "Eye")) %>%
    mutate(
      !!pct_name := 100 * (.data[[var]] / .data[[baseline_name]])
    )
}

add_all_baselines <- function(df, vars) {
  for (var in vars) {
    df <- add_baseline_for_layer(df, var)
  }
  df
}

find_interaction_term <- function(coef_names, x = "YSO", fac = "aHSCT") {
  pat1 <- paste0("^", x, ":", fac)
  pat2 <- paste0("^", fac, ".*:", x, "$")
  
  hits <- coef_names[grepl(pat1, coef_names) | grepl(pat2, coef_names)]
  
  if (length(hits) != 1) {
    stop(
      "Could not uniquely identify the interaction term. Found: ",
      paste(hits, collapse = ", "),
      "\nCoefficient names were:\n",
      paste(coef_names, collapse = ", ")
    )
  }
  
  hits[1]
}

get_fixed_effect_p <- function(model, term_names) {
  coef_table <- summary(model)$coefficients
  term_found <- intersect(term_names, rownames(coef_table))
  p_col <- intersect(c("Pr(>|t|)", "Pr(>|z|)", "p.value"), colnames(coef_table))
  
  if (length(term_found) == 1 && length(p_col) >= 1) {
    return(unname(coef_table[term_found[1], p_col[1]]))
  }
  
  NA_real_
}


############################################################
# 4. Descriptive summaries
############################################################

make_overview_table <- function(df) {
  df %>%
    group_by(aHSCT) %>%
    summarise(
      Cohort = dplyr::recode(as.character(first(aHSCT)), !!!cohort_label_map),
      TotalPatients = n_distinct(ID),
      TotalEyes = n_distinct(ID, Eye),
      TotalRows = n(),
      LeftEyeRows = sum(Eye == "left", na.rm = TRUE),
      RightEyeRows = sum(Eye == "right", na.rm = TRUE),
      MacularScanRows_GCIPL_nonmissing = sum(!is.na(GCIPL)),
      RingScanRows_pRNFLG_nonmissing = sum(!is.na(pRNFL_G)),
      .groups = "drop"
    ) %>%
    select(Cohort, everything(), -aHSCT)
}

make_dataset_summary <- function(df, label = "dataset") {
  patient_followup <- df %>%
    group_by(aHSCT, ID) %>%
    summarise(
      n_rows_patient = n(),
      n_eyes_patient = n_distinct(Eye),
      min_YSO = min(YSO, na.rm = TRUE),
      max_YSO = max(YSO, na.rm = TRUE),
      followup_span_YSO = max_YSO - min_YSO,
      baseline_EDSSmax = first(EDSSmax[!is.na(EDSSmax)]),
      AAO_first = first(AAO[!is.na(AAO)]),
      Sex_first = first(Sex[!is.na(Sex)]),
      .groups = "drop"
    )
  
  eye_followup <- df %>%
    group_by(aHSCT, ID, Eye) %>%
    summarise(
      n_rows_eye = n(),
      min_YSO = min(YSO, na.rm = TRUE),
      max_YSO = max(YSO, na.rm = TRUE),
      followup_span_YSO = max_YSO - min_YSO,
      .groups = "drop"
    )
  
  summary_patients <- patient_followup %>%
    group_by(aHSCT) %>%
    summarise(
      Dataset = label,
      Cohort = dplyr::recode(as.character(first(aHSCT)), !!!cohort_label_map),
      N_patients = n_distinct(ID),
      Mean_rows_per_patient = mean(n_rows_patient, na.rm = TRUE),
      Median_rows_per_patient = median(n_rows_patient, na.rm = TRUE),
      Mean_eyes_per_patient = mean(n_eyes_patient, na.rm = TRUE),
      Mean_followup_span_YSO_patient = mean(followup_span_YSO, na.rm = TRUE),
      Median_followup_span_YSO_patient = median(followup_span_YSO, na.rm = TRUE),
      IQR_followup_span_YSO_patient = IQR(followup_span_YSO, na.rm = TRUE),
      Min_YSO = min(min_YSO, na.rm = TRUE),
      Max_YSO = max(max_YSO, na.rm = TRUE),
      Median_EDSSmax = median(baseline_EDSSmax, na.rm = TRUE),
      IQR_EDSSmax = IQR(baseline_EDSSmax, na.rm = TRUE),
      Mean_AAO = mean(AAO_first, na.rm = TRUE),
      Median_AAO = median(AAO_first, na.rm = TRUE),
      Female_n = sum(Sex_first == "female", na.rm = TRUE),
      Female_pct = 100 * mean(Sex_first == "female", na.rm = TRUE),
      .groups = "drop"
    )
  
  summary_eyes <- eye_followup %>%
    group_by(aHSCT) %>%
    summarise(
      N_eyes = n(),
      Mean_rows_per_eye = mean(n_rows_eye, na.rm = TRUE),
      Median_rows_per_eye = median(n_rows_eye, na.rm = TRUE),
      Mean_followup_span_YSO_eye = mean(followup_span_YSO, na.rm = TRUE),
      Median_followup_span_YSO_eye = median(followup_span_YSO, na.rm = TRUE),
      IQR_followup_span_YSO_eye = IQR(followup_span_YSO, na.rm = TRUE),
      .groups = "drop"
    )
  
  summary_rows <- df %>%
    group_by(aHSCT) %>%
    summarise(N_rows = n(), .groups = "drop")
  
  summary_patients %>%
    left_join(summary_eyes, by = "aHSCT") %>%
    left_join(summary_rows, by = "aHSCT") %>%
    select(-aHSCT)
}


############################################################
# 5. Core model functions
############################################################

extract_model_results <- function(full_reml, full_ml, reduced_ml, var, analysis_label) {
  lrt <- anova(reduced_ml, full_ml)
  p_int <- lrt$`Pr(>Chisq)`[2]
  
  fe <- fixef(full_reml)
  V  <- vcov(full_reml)
  
  if (!("YSO" %in% names(fe))) {
    stop("The model for ", var, " does not contain coefficient 'YSO'.")
  }
  
  int_term <- find_interaction_term(names(fe), x = "YSO", fac = "aHSCT")
  
  slope_no <- unname(fe["YSO"])
  se_no    <- sqrt(V["YSO", "YSO"])
  
  diff_yes_minus_no <- unname(fe[int_term])
  se_diff <- sqrt(V[int_term, int_term])
  
  slope_yes <- slope_no + diff_yes_minus_no
  se_yes <- sqrt(
    V["YSO", "YSO"] +
      V[int_term, int_term] +
      2 * V["YSO", int_term]
  )
  
  diff_ci_low  <- diff_yes_minus_no - 1.96 * se_diff
  diff_ci_high <- diff_yes_minus_no + 1.96 * se_diff
  
  r2 <- MuMIn::r.squaredGLMM(full_reml)
  
  tibble(
    Analysis = analysis_label,
    Variable = var,
    Layer = clean_layer_name(var),
    Slope_aHSCT_No = slope_no,
    SE_aHSCT_No = se_no,
    Slope_aHSCT_Yes = slope_yes,
    SE_aHSCT_Yes = se_yes,
    Slope_Difference_Yes_minus_No = diff_yes_minus_no,
    SE_Difference = se_diff,
    Diff_CI95_low = diff_ci_low,
    Diff_CI95_high = diff_ci_high,
    Interaction_P_Value_LRT = p_int,
    AIC_ML = AIC(full_ml),
    BIC_ML = BIC(full_ml),
    R2_conditional_REML = r2[1, "R2c"],
    R2_marginal_REML = r2[1, "R2m"]
  )
}

fit_lmm_pair <- function(df, var, full_formula, reduced_formula, analysis_label) {
  full_reml <- lmer(full_formula, data = df, REML = TRUE,  na.action = na.exclude)
  full_ml   <- lmer(full_formula, data = df, REML = FALSE, na.action = na.exclude)
  red_ml    <- lmer(reduced_formula, data = df, REML = FALSE, na.action = na.exclude)
  
  extract_model_results(
    full_reml = full_reml,
    full_ml = full_ml,
    reduced_ml = red_ml,
    var = var,
    analysis_label = analysis_label
  )
}

run_original_model_table <- function(df, vars, label) {
  bind_rows(lapply(vars, function(var) {
    full_formula <- as.formula(
      paste(var, "~ YSO * aHSCT + Sex + AAO + EDSSmax + (1 | ID)")
    )
    reduced_formula <- as.formula(
      paste(var, "~ YSO + aHSCT + Sex + AAO + EDSSmax + (1 | ID)")
    )
    
    fit_lmm_pair(df, var, full_formula, reduced_formula, label)
  }))
}

run_baseline_adjusted_table <- function(df, vars, label) {
  bind_rows(lapply(vars, function(var) {
    baseline_var <- paste0("baseline_", var)
    
    df_var <- df %>%
      filter(!is.na(.data[[var]]), !is.na(.data[[baseline_var]]))
    
    full_formula <- as.formula(
      paste(var, "~ YSO * aHSCT +", baseline_var, "+ Sex + AAO + EDSSmax + (1 | ID)")
    )
    reduced_formula <- as.formula(
      paste(var, "~ YSO + aHSCT +", baseline_var, "+ Sex + AAO + EDSSmax + (1 | ID)")
    )
    
    fit_lmm_pair(df_var, var, full_formula, reduced_formula, label)
  }))
}

run_baseline_interaction_adjusted_table <- function(df, vars, label) {
  bind_rows(lapply(vars, function(var) {
    baseline_var <- paste0("baseline_", var)
    
    df_var <- df %>%
      filter(!is.na(.data[[var]]), !is.na(.data[[baseline_var]]))
    
    full_formula <- as.formula(
      paste(
        var,
        "~ YSO * aHSCT + Sex + AAO + EDSSmax +",
        baseline_var, "+ YSO:", baseline_var, "+ (1 | ID)"
      )
    )
    reduced_formula <- as.formula(
      paste(
        var,
        "~ YSO + aHSCT + Sex + AAO + EDSSmax +",
        baseline_var, "+ YSO:", baseline_var, "+ (1 | ID)"
      )
    )
    
    fit_lmm_pair(df_var, var, full_formula, reduced_formula, label)
  }))
}

run_percentage_model_table <- function(df, vars, label) {
  bind_rows(lapply(vars, function(var) {
    pct_var      <- paste0("pct_", var)
    baseline_var <- paste0("baseline_", var)
    
    df_var <- df %>%
      filter(!is.na(.data[[pct_var]]), !is.na(.data[[baseline_var]]))
    
  full_formula <- as.formula(
    paste(
      pct_var,
      "~ YSO * aHSCT + Sex + AAO + EDSSmax +",
      baseline_var,
      "+ (1 | ID)"
    )
  )

  reduced_formula <- as.formula(
    paste(
      pct_var,
      "~ YSO + aHSCT + Sex + AAO + EDSSmax +",
      baseline_var,
      "+ (1 | ID)"
    )
  )
    
    fit_lmm_pair(df_var, var, full_formula, reduced_formula, label)
  }))
}


############################################################
# 6. Baseline confounder check
############################################################

run_baseline_confounder_check <- function(df, vars, dataset_label = "full dataset") {
  bind_rows(lapply(vars, function(var) {
    baseline_var <- paste0("baseline_", var)
    
    df_var <- df %>%
      filter(
        !is.na(.data[[var]]),
        !is.na(.data[[baseline_var]]),
        !is.na(YSO),
        !is.na(aHSCT),
        !is.na(Sex),
        !is.na(AAO),
        !is.na(EDSSmax)
      )
    
    if (nrow(df_var) < 10) {
      warning("Skipping ", var, ": too few complete observations.")
      return(tibble())
    }
    
    model0_ml <- lmer(
      as.formula(paste(var, "~ YSO * aHSCT + Sex + AAO + EDSSmax + (1 | ID)")),
      data = df_var, REML = FALSE, na.action = na.exclude
    )
    model1_ml <- lmer(
      as.formula(paste(var, "~ YSO * aHSCT + Sex + AAO + EDSSmax +", baseline_var, "+ (1 | ID)")),
      data = df_var, REML = FALSE, na.action = na.exclude
    )
    model2_ml <- lmer(
      as.formula(
        paste(var, "~ YSO * aHSCT + Sex + AAO + EDSSmax +",
              baseline_var, "+ YSO:", baseline_var, "+ (1 | ID)")
      ),
      data = df_var, REML = FALSE, na.action = na.exclude
    )
    
    model0_reduced_ml <- lmer(
      as.formula(paste(var, "~ YSO + aHSCT + Sex + AAO + EDSSmax + (1 | ID)")),
      data = df_var, REML = FALSE, na.action = na.exclude
    )
    model1_reduced_ml <- lmer(
      as.formula(paste(var, "~ YSO + aHSCT + Sex + AAO + EDSSmax +", baseline_var, "+ (1 | ID)")),
      data = df_var, REML = FALSE, na.action = na.exclude
    )
    model2_reduced_ml <- lmer(
      as.formula(
        paste(var, "~ YSO + aHSCT + Sex + AAO + EDSSmax +",
              baseline_var, "+ YSO:", baseline_var, "+ (1 | ID)")
      ),
      data = df_var, REML = FALSE, na.action = na.exclude
    )
    
    model0_reml <- lmer(
      as.formula(paste(var, "~ YSO * aHSCT + Sex + AAO + EDSSmax + (1 | ID)")),
      data = df_var, REML = TRUE, na.action = na.exclude
    )
    model1_reml <- lmer(
      as.formula(paste(var, "~ YSO * aHSCT + Sex + AAO + EDSSmax +", baseline_var, "+ (1 | ID)")),
      data = df_var, REML = TRUE, na.action = na.exclude
    )
    model2_reml <- lmer(
      as.formula(
        paste(var, "~ YSO * aHSCT + Sex + AAO + EDSSmax +",
              baseline_var, "+ YSO:", baseline_var, "+ (1 | ID)")
      ),
      data = df_var, REML = TRUE, na.action = na.exclude
    )
    
    int0 <- find_interaction_term(names(fixef(model0_reml)), x = "YSO", fac = "aHSCT")
    int1 <- find_interaction_term(names(fixef(model1_reml)), x = "YSO", fac = "aHSCT")
    int2 <- find_interaction_term(names(fixef(model2_reml)), x = "YSO", fac = "aHSCT")
    
    beta0 <- unname(fixef(model0_reml)[int0])
    beta1 <- unname(fixef(model1_reml)[int1])
    beta2 <- unname(fixef(model2_reml)[int2])
    
    p_yso_baseline <- get_fixed_effect_p(
      model2_reml,
      c(paste0("YSO:", baseline_var), paste0(baseline_var, ":YSO"))
    )
    
    tibble(
      Dataset = dataset_label,
      Variable = var,
      Layer = clean_layer_name(var),
      aHSCT_slope_diff_original = beta0,
      aHSCT_slope_diff_plus_baseline = beta1,
      aHSCT_slope_diff_plus_baseline_and_YSOxb = beta2,
      Percent_change_original_to_plus_baseline =
        ifelse(beta0 != 0, 100 * (beta1 - beta0) / beta0, NA_real_),
      Percent_change_original_to_plus_baseline_and_YSOxb =
        ifelse(beta0 != 0, 100 * (beta2 - beta0) / beta0, NA_real_),
      LRT_p_original_vs_plus_baseline = anova(model0_ml, model1_ml)$`Pr(>Chisq)`[2],
      LRT_p_plus_baseline_vs_plus_baseline_and_YSOxb = anova(model1_ml, model2_ml)$`Pr(>Chisq)`[2],
      LRT_p_original_vs_plus_baseline_and_YSOxb = anova(model0_ml, model2_ml)$`Pr(>Chisq)`[2],
      P_value_YSO_by_baseline_term = p_yso_baseline,
      AIC_original = AIC(model0_ml),
      AIC_plus_baseline = AIC(model1_ml),
      AIC_plus_baseline_and_YSOxb = AIC(model2_ml),
      BIC_original = BIC(model0_ml),
      BIC_plus_baseline = BIC(model1_ml),
      BIC_plus_baseline_and_YSOxb = BIC(model2_ml),
      P_aHSCT_slope_diff_original = anova(model0_reduced_ml, model0_ml)$`Pr(>Chisq)`[2],
      P_aHSCT_slope_diff_plus_baseline = anova(model1_reduced_ml, model1_ml)$`Pr(>Chisq)`[2],
      P_aHSCT_slope_diff_plus_baseline_and_YSOxb =
        anova(model2_reduced_ml, model2_ml)$`Pr(>Chisq)`[2]
    )
  }))
}


############################################################
# 7. YSO-window restriction analysis
############################################################

get_central_yso_window <- function(df, keep_percent) {
  df_yes <- df %>% filter(aHSCT == "yes", !is.na(YSO))
  
  if (keep_percent == 100) {
    return(tibble(
      Dataset = "100% central aHSCT YSO window",
      Restriction_percent = 100,
      lower_q = 0,
      upper_q = 1,
      YSO_low = min(df_yes$YSO, na.rm = TRUE),
      YSO_high = max(df_yes$YSO, na.rm = TRUE),
      Is_full_dataset = FALSE
    ))
  }
  
  alpha <- (1 - keep_percent / 100) / 2
  
  tibble(
    Dataset = paste0(keep_percent, "% central aHSCT YSO window"),
    Restriction_percent = keep_percent,
    lower_q = alpha,
    upper_q = 1 - alpha,
    YSO_low = as.numeric(quantile(df_yes$YSO, probs = alpha, na.rm = TRUE)),
    YSO_high = as.numeric(quantile(df_yes$YSO, probs = 1 - alpha, na.rm = TRUE)),
    Is_full_dataset = FALSE
  )
}

build_dataset_for_window <- function(df, is_full_dataset, yso_low, yso_high) {
  if (isTRUE(is_full_dataset)) {
    return(df)
  }
  
  df %>%
    filter(
      aHSCT == "yes" |
        (aHSCT == "no" & !is.na(YSO) & YSO >= yso_low & YSO <= yso_high)
    )
}

run_restriction_window_analysis <- function(df, vars) {
  restriction_levels <- seq(100, 70, by = -5)
  
  dataset_order <- c(
    "Full dataset (unrestricted)",
    "100% central aHSCT YSO window",
    "95% central aHSCT YSO window",
    "90% central aHSCT YSO window",
    "85% central aHSCT YSO window",
    "80% central aHSCT YSO window",
    "75% central aHSCT YSO window",
    "70% central aHSCT YSO window"
  )
  
  analysis_windows <- bind_rows(
    tibble(
      Dataset = "Full dataset (unrestricted)",
      Restriction_percent = NA_real_,
      lower_q = NA_real_,
      upper_q = NA_real_,
      YSO_low = NA_real_,
      YSO_high = NA_real_,
      Is_full_dataset = TRUE
    ),
    bind_rows(lapply(restriction_levels, function(k) get_central_yso_window(df, k)))
  ) %>%
    mutate(Dataset = factor(Dataset, levels = dataset_order)) %>%
    arrange(Dataset)
  
  restricted_datasets <- setNames(
    lapply(seq_len(nrow(analysis_windows)), function(i) {
      build_dataset_for_window(
        df = df,
        is_full_dataset = analysis_windows$Is_full_dataset[i],
        yso_low = analysis_windows$YSO_low[i],
        yso_high = analysis_windows$YSO_high[i]
      )
    }),
    as.character(analysis_windows$Dataset)
  )
  
  results <- bind_rows(lapply(seq_len(nrow(analysis_windows)), function(i) {
    window_i <- analysis_windows[i, ]
    dataset_name <- as.character(window_i$Dataset)
    
    run_baseline_adjusted_table(
      df = restricted_datasets[[dataset_name]],
      vars = vars,
      label = dataset_name
    ) %>%
      mutate(
        Dataset = dataset_name,
        Restriction_percent = window_i$Restriction_percent,
        YSO_low = window_i$YSO_low,
        YSO_high = window_i$YSO_high,
        Is_full_dataset = window_i$Is_full_dataset,
        .before = 1
      )
  })) %>%
    mutate(Dataset = factor(Dataset, levels = dataset_order)) %>%
    arrange(Dataset, Variable)
  
  summaries <- bind_rows(lapply(seq_len(nrow(analysis_windows)), function(i) {
    window_i <- analysis_windows[i, ]
    dataset_name <- as.character(window_i$Dataset)
    
    make_dataset_summary(restricted_datasets[[dataset_name]], label = dataset_name) %>%
      mutate(
        Dataset = dataset_name,
        Restriction_percent = window_i$Restriction_percent,
        YSO_low = window_i$YSO_low,
        YSO_high = window_i$YSO_high,
        Is_full_dataset = window_i$Is_full_dataset,
        .before = 1
      )
  })) %>%
    mutate(Dataset = factor(Dataset, levels = dataset_order)) %>%
    arrange(Dataset, Cohort)
  
  control_df <- df %>% filter(aHSCT == "no", !is.na(YSO))
  ahsct_df   <- df %>% filter(aHSCT == "yes", !is.na(YSO))
  
  coverage <- bind_rows(lapply(seq_len(nrow(analysis_windows)), function(i) {
    window_i <- analysis_windows[i, ]
    dataset_name <- as.character(window_i$Dataset)
    
    if (isTRUE(window_i$Is_full_dataset)) {
      control_in <- control_df
      ahsct_in <- ahsct_df
      yso_interval <- "Unrestricted"
    } else {
      control_in <- control_df %>%
        filter(YSO >= window_i$YSO_low, YSO <= window_i$YSO_high)
      ahsct_in <- ahsct_df %>%
        filter(YSO >= window_i$YSO_low, YSO <= window_i$YSO_high)
      yso_interval <- paste0(round(window_i$YSO_low, 2), " to ",
                             round(window_i$YSO_high, 2), " years")
    }
    
    tibble(
      Dataset = dataset_name,
      Restriction_percent = window_i$Restriction_percent,
      YSO_low = window_i$YSO_low,
      YSO_high = window_i$YSO_high,
      Is_full_dataset = window_i$Is_full_dataset,
      YSO_interval = yso_interval,
      Control_rows_in_window = nrow(control_in),
      Control_rows_total = nrow(control_df),
      Control_rows_retained_pct = 100 * nrow(control_in) / nrow(control_df),
      Control_patients_in_window = n_distinct(control_in$ID),
      Control_patients_total = n_distinct(control_df$ID),
      Control_patients_retained_pct =
        100 * n_distinct(control_in$ID) / n_distinct(control_df$ID),
      Control_eyes_in_window = control_in %>% distinct(ID, Eye) %>% nrow(),
      Control_eyes_total = control_df %>% distinct(ID, Eye) %>% nrow(),
      Control_eyes_retained_pct =
        100 * (control_in %>% distinct(ID, Eye) %>% nrow()) /
        (control_df %>% distinct(ID, Eye) %>% nrow()),
      aHSCT_rows_in_window = nrow(ahsct_in),
      aHSCT_rows_total = nrow(ahsct_df),
      aHSCT_rows_retained_pct = 100 * nrow(ahsct_in) / nrow(ahsct_df),
      aHSCT_patients_in_window = n_distinct(ahsct_in$ID),
      aHSCT_patients_total = n_distinct(ahsct_df$ID),
      aHSCT_patients_retained_pct =
        100 * n_distinct(ahsct_in$ID) / n_distinct(ahsct_df$ID),
      aHSCT_eyes_in_window = ahsct_in %>% distinct(ID, Eye) %>% nrow(),
      aHSCT_eyes_total = ahsct_df %>% distinct(ID, Eye) %>% nrow(),
      aHSCT_eyes_retained_pct =
        100 * (ahsct_in %>% distinct(ID, Eye) %>% nrow()) /
        (ahsct_df %>% distinct(ID, Eye) %>% nrow())
    )
  })) %>%
    mutate(Dataset = factor(Dataset, levels = dataset_order)) %>%
    arrange(Dataset)
  
  non_na_layer_counts <- bind_rows(lapply(seq_len(nrow(analysis_windows)), function(i) {
    window_i <- analysis_windows[i, ]
    dataset_name <- as.character(window_i$Dataset)
    df_i <- restricted_datasets[[dataset_name]]
    
    bind_rows(
      df_i %>%
        filter(aHSCT == "no") %>%
        summarise(
          Dataset = dataset_name,
          Cohort = "Control",
          Restriction_percent = window_i$Restriction_percent,
          YSO_low = window_i$YSO_low,
          YSO_high = window_i$YSO_high,
          N_rows_GCIPL_nonNA = sum(!is.na(GCIPL)),
          N_rows_pRNFLG_nonNA = sum(!is.na(pRNFL_G))
        ),
      df_i %>%
        filter(aHSCT == "yes") %>%
        summarise(
          Dataset = dataset_name,
          Cohort = "aHSCT",
          Restriction_percent = window_i$Restriction_percent,
          YSO_low = window_i$YSO_low,
          YSO_high = window_i$YSO_high,
          N_rows_GCIPL_nonNA = sum(!is.na(GCIPL)),
          N_rows_pRNFLG_nonNA = sum(!is.na(pRNFL_G))
        )
    )
  })) %>%
    mutate(Dataset = factor(Dataset, levels = dataset_order)) %>%
    arrange(Dataset, Cohort)
  
  augmented_summary <- summaries %>%
    left_join(
      coverage %>%
        select(
          Dataset,
          Restriction_percent,
          YSO_low,
          YSO_high,
          YSO_interval,
          Control_rows_retained_pct,
          Control_patients_retained_pct,
          Control_eyes_retained_pct
        ),
      by = c("Dataset", "Restriction_percent", "YSO_low", "YSO_high")
    ) %>%
    left_join(
      non_na_layer_counts,
      by = c("Dataset", "Cohort", "Restriction_percent", "YSO_low", "YSO_high")
    ) %>%
    arrange(Dataset, Cohort)
  
  list(
    analysis_windows = analysis_windows,
    restricted_datasets = restricted_datasets,
    results = results,
    summaries = summaries,
    coverage = coverage,
    non_na_layer_counts = non_na_layer_counts,
    augmented_summary = augmented_summary,
    dataset_order = dataset_order
  )
}


############################################################
# 8. Plotting functions
############################################################

plot_percentage_sensitivity <- function(results, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  plot_df <- results %>%
    filter(Analysis == "Percentage-normalized model - full dataset") %>%
    mutate(
      Layer = factor(Layer, levels = clean_layer_name(oct_vars)),
      Sig = if_else(Interaction_P_Value_LRT < 0.05, "p < 0.05", "p >= 0.05"),
      p_label = format_p(Interaction_P_Value_LRT)
    ) %>%
    arrange(Layer)
  
  x_span <- diff(range(c(plot_df$Diff_CI95_low, plot_df$Diff_CI95_high), na.rm = TRUE))
  if (is.na(x_span) || x_span == 0) x_span <- 1
  x_right <- max(plot_df$Diff_CI95_high, na.rm = TRUE) + 0.05 * x_span
  
  p <- ggplot(plot_df, aes(x = Slope_Difference_Yes_minus_No, y = Layer)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
    geom_errorbarh(
      aes(xmin = Diff_CI95_low, xmax = Diff_CI95_high, color = Sig),
      height = 0.18,
      linewidth = 0.8
    ) +
    geom_point(aes(color = Sig), size = 3) +
    geom_text(aes(x = x_right, label = p_label), hjust = 0, size = 3.8, color = "black") +
    scale_color_manual(
      values = c("p < 0.05" = "#1b9e69", "p >= 0.05" = "grey30"),
      name = NULL
    ) +
    coord_cartesian(clip = "off") +
    theme_minimal(base_size = 13) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "top",
      axis.title.y = element_blank(),
      plot.margin = margin(5.5, 70, 5.5, 5.5)
    ) +
    labs(
      x = "Slope difference (aHSCT - control), % of baseline/year",
      y = NULL
    )
  
  ggsave(file.path(out_dir, "percentage_sensitivity_full_dataset_forest.png"),
         p, width = 9, height = 4.8, dpi = 400)
  ggsave(file.path(out_dir, "percentage_sensitivity_full_dataset_forest.pdf"),
         p, width = 9, height = 4.8)
  
  p
}

plot_restriction_window_sensitivity <- function(results, dataset_order, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  panel_order <- clean_layer_name(oct_vars)
  
  plot_df <- results %>%
    mutate(
      Layer = factor(Layer, levels = panel_order),
      Restriction_label = factor(Dataset, levels = rev(dataset_order)),
      Sig = if_else(Interaction_P_Value_LRT < 0.05, "p < 0.05", "p >= 0.05"),
      p_label = format_p(Interaction_P_Value_LRT)
    ) %>%
    arrange(Layer, Restriction_label)
  
  make_single_layer_plot <- function(df, layer_name, show_legend = FALSE) {
    df_layer <- df %>% filter(Layer == layer_name)
    
    x_span <- max(df_layer$Diff_CI95_high, na.rm = TRUE) -
      min(df_layer$Diff_CI95_low, na.rm = TRUE)
    if (is.na(x_span) || x_span == 0) x_span <- 1
    
    x_right <- max(df_layer$Diff_CI95_high, na.rm = TRUE) + 0.08 * x_span
    
    ggplot(df_layer, aes(x = Slope_Difference_Yes_minus_No, y = Restriction_label)) +
      geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5, color = "black") +
      geom_errorbarh(
        aes(xmin = Diff_CI95_low, xmax = Diff_CI95_high, color = Sig),
        height = 0.16,
        linewidth = 0.8
      ) +
      geom_point(aes(color = Sig), size = 2.8) +
      geom_text(
        aes(x = x_right, label = p_label),
        hjust = 0,
        size = 3.3,
        color = "black",
        show.legend = FALSE
      ) +
      scale_color_manual(
        values = c("p < 0.05" = "#1b9e69", "p >= 0.05" = "grey35"),
        name = NULL
      ) +
      coord_cartesian(clip = "off") +
      labs(
        title = layer_name,
        x = "Difference in yearly atrophy rate\n(aHSCT - control), micrometers/year",
        y = NULL
      ) +
      theme_minimal(base_size = 12) +
      theme(
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(linewidth = 0.25, color = "grey85"),
        plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
        axis.text.y = element_text(size = 9),
        axis.text.x = element_text(size = 9),
        axis.title.x = element_text(size = 10),
        legend.position = if (show_legend) "top" else "none",
        plot.margin = margin(8, 55, 8, 8)
      )
  }
  
  plots <- lapply(seq_along(panel_order), function(i) {
    make_single_layer_plot(plot_df, panel_order[i], show_legend = TRUE)
  })
  
  p_combined <- plot_grid(
    plots[[1]], plots[[2]],
    plots[[3]], plots[[4]],
    plots[[5]], NULL,
    ncol = 2,
    align = "hv",
    axis = "tblr",
    labels = c("a", "b", "c", "d", "e", ""),
    label_size = 14,
    label_fontface = "bold",
    label_x = 0.02,
    label_y = 0.98,
    hjust = 0,
    vjust = 1
  )
  
  ggsave(file.path(out_dir, "restriction_window_forest.png"),
         p_combined, width = 14, height = 12, dpi = 600, bg = "white")
  ggsave(file.path(out_dir, "restriction_window_forest.tiff"),
         p_combined, width = 14, height = 12, dpi = 600,
         compression = "lzw", bg = "white")
  ggsave(file.path(out_dir, "restriction_window_forest.pdf"),
         p_combined, width = 14, height = 12, bg = "white")
  
  p_combined
}

plot_main_figure2 <- function(df, vars, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  get_adjusted_intercept <- function(df_var, model, aHSCT_level, baseline_var) {
    mean_AAO <- mean(df_var$AAO, na.rm = TRUE)
    mean_EDSSmax <- mean(df_var$EDSSmax, na.rm = TRUE)
    mean_baseline <- mean(df_var[[baseline_var]], na.rm = TRUE)
    mode_Sex <- names(sort(table(df_var$Sex), decreasing = TRUE))[1]
    
    coefs <- fixef(model)
    intercept <- unname(coefs["(Intercept)"])
    
    aHSCT_effect <- 0
    if (aHSCT_level == "yes") {
      aHSCT_term <- names(coefs)[grepl("^aHSCT", names(coefs)) & !grepl(":", names(coefs))]
      if (length(aHSCT_term) == 1) {
        aHSCT_effect <- unname(coefs[aHSCT_term])
      }
    }
    
    sex_effect <- 0
    sex_term <- names(coefs)[grepl("^Sex", names(coefs)) & !grepl(":", names(coefs))]
    if (length(sex_term) == 1) {
      sex_level_name <- sub("^Sex", "", sex_term)
      if (mode_Sex == sex_level_name) {
        sex_effect <- unname(coefs[sex_term])
      }
    }
    
    AAO_effect <- if ("AAO" %in% names(coefs)) unname(coefs["AAO"]) * mean_AAO else 0
    EDSS_effect <- if ("EDSSmax" %in% names(coefs)) unname(coefs["EDSSmax"]) * mean_EDSSmax else 0
    baseline_effect <- if (baseline_var %in% names(coefs)) {
      unname(coefs[baseline_var]) * mean_baseline
    } else {
      0
    }
    
    intercept + aHSCT_effect + sex_effect + AAO_effect + EDSS_effect + baseline_effect
  }
  
  summary_counts <- list()
  
  for (var in vars) {
    var_dir <- file.path(out_dir, var)
    dir.create(var_dir, recursive = TRUE, showWarnings = FALSE)
    
    baseline_var <- paste0("baseline_", var)
    
    df_var <- df %>%
      filter(!is.na(.data[[var]]), !is.na(.data[[baseline_var]]))
    
    summary_counts[[var]] <- df_var %>%
      group_by(aHSCT) %>%
      summarise(N = n(), .groups = "drop") %>%
      mutate(Variable = var, Layer = clean_layer_name(var))
    
    full_formula <- as.formula(
      paste(var, "~ YSO * aHSCT +", baseline_var, "+ Sex + AAO + EDSSmax + (1 | ID)")
    )
    reduced_formula <- as.formula(
      paste(var, "~ YSO + aHSCT +", baseline_var, "+ Sex + AAO + EDSSmax + (1 | ID)")
    )
    
    full_model <- lmer(full_formula, data = df_var, REML = TRUE, na.action = na.exclude)
    full_model_ml <- lmer(full_formula, data = df_var, REML = FALSE, na.action = na.exclude)
    reduced_model_ml <- lmer(reduced_formula, data = df_var, REML = FALSE, na.action = na.exclude)
    
    intercept_no <- get_adjusted_intercept(df_var, full_model, "no", baseline_var)
    intercept_yes <- get_adjusted_intercept(df_var, full_model, "yes", baseline_var)
    
    slope_no <- unname(fixef(full_model)["YSO"])
    int_term <- find_interaction_term(names(fixef(full_model)), x = "YSO", fac = "aHSCT")
    slope_yes <- slope_no + unname(fixef(full_model)[int_term])
    
    x_max <- max(df_var$YSO, na.rm = TRUE)
    trend_data <- tibble(
      YSO = c(0, x_max),
      Thickness_No = intercept_no + slope_no * c(0, x_max),
      Thickness_Yes = intercept_yes + slope_yes * c(0, x_max)
    )
    
    p_num <- anova(reduced_model_ml, full_model_ml)$`Pr(>Chisq)`[2]
    p_val <- format_p(p_num, prefix = "p-value: ")
    
    plot <- ggplot(df_var, aes(x = YSO, y = .data[[var]], color = factor(aHSCT))) +
      geom_line(aes(group = interaction(ID, Eye)), alpha = 0.3, size = 1.5) +
      geom_point(aes(shape = aHSCT), size = 2, show.legend = FALSE) +
      geom_line(
        aes(x = YSO, y = Thickness_No),
        data = trend_data,
        color = "grey30",
        size = 3,
        group = 1
      ) +
      geom_line(
        aes(x = YSO, y = Thickness_Yes),
        data = trend_data,
        color = "#1b9e69",
        size = 3,
        group = 1
      ) +
      scale_color_manual(values = c("grey30", "#1b9e69"),
                         labels = c("Control", "aHSCT")) +
      labs(
        x = "Years Since Disease Onset",
        y = paste(clean_layer_name(var), "Thickness (\u00b5m)"),
        color = "Cohort"
      ) +
      theme_minimal(base_size = 48) +
      theme(
        plot.title = element_text(size = 48, face = "bold", hjust = 0.5),
        axis.title.x = element_text(size = 48, face = "bold"),
        axis.title.y = element_text(size = 48, face = "bold"),
        legend.title = element_blank(),
        legend.text = element_text(size = 48),
        legend.position = c(0.98, 0.98),
        legend.justification = c("right", "top"),
        legend.background = element_blank(),
        legend.key = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "black"),
        axis.ticks.x = element_line(size = 0.3),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
      ) +
      guides(
        color = guide_legend(
          override.aes = list(alpha = 1, size = 10)
        )
      ) +
      annotate(
        "text",
        x = Inf, y = Inf,
        label = p_val,
        size = 14, color = "black",
        hjust = 1.1, vjust = 6
      )
    
    ggsave(file.path(var_dir, paste0(var, ".tiff")),
           plot = plot, width = 25, height = 12, dpi = 300,
           units = "in", device = "tiff")
    ggsave(file.path(var_dir, paste0(var, ".png")),
           plot = plot, width = 25, height = 12, dpi = 300,
           units = "in", device = "png")
    ggsave(file.path(var_dir, paste0(var, ".pdf")),
           plot = plot, width = 25, height = 12, dpi = 300,
           units = "in", device = "pdf")
    ggsave(file.path(var_dir, paste0(var, ".svg")),
           plot = plot, width = 25, height = 12, dpi = 300,
           units = "in", device = "svg")
    
    print(plot)
  }
  
  summary_counts_df <- bind_rows(
    lapply(names(summary_counts), function(var) {
      summary_counts[[var]] %>% mutate(Variable = var)
    }),
    .id = "VarIndex"
  ) %>%
    select(Variable, aHSCT, N, Layer)
  
  file_paths_tiff <- c(
    file.path(out_dir, "pRNFL_G", "pRNFL_G.tiff"),
    file.path(out_dir, "pRNFL_T", "pRNFL_T.tiff"),
    file.path(out_dir, "pRNFL_PMB", "pRNFL_PMB.tiff"),
    file.path(out_dir, "GCIPL", "GCIPL.tiff"),
    file.path(out_dir, "INL", "INL.tiff")
  )
  
  plot_grobs <- lapply(file_paths_tiff, function(fp) {
    ggdraw() + draw_image(image_read(fp))
  })
  
  labeled_grobs <- Map(function(plot_obj, label) {
    plot_obj + draw_label(label, x = 0.02, y = 1.12,
                          hjust = 0, vjust = 1,
                          size = 16, fontface = "bold")
  }, plot_grobs, c("a)", "b)", "c)", "d)", "e)"))
  
  labeled_grobs <- lapply(labeled_grobs, function(grob) {
    grob + theme(plot.margin = margin(30, 5, 0, 10))
  })
  
  final_combined_plot <- plot_grid(
    labeled_grobs[[1]], labeled_grobs[[2]],
    labeled_grobs[[3]], labeled_grobs[[4]],
    labeled_grobs[[5]],
    ncol = 2
  ) + theme(plot.background = element_rect(fill = "white", color = NA))
  
  ggsave(file.path(out_dir, "figure2_combined.png"),
         final_combined_plot, width = 25, height = 20,
         units = "cm", dpi = 600)
  ggsave(file.path(out_dir, "figure2_combined.tiff"),
         final_combined_plot, width = 25, height = 20,
         units = "cm", dpi = 600)
  ggsave(file.path(out_dir, "figure2_combined.pdf"),
         final_combined_plot, width = 25, height = 20,
         units = "cm", dpi = 600)
  ggsave(file.path(out_dir, "figure2_combined.svg"),
         final_combined_plot, width = 25, height = 20,
         units = "cm", dpi = 600)
  
  list(
    combined_plot = final_combined_plot,
    summary_counts = summary_counts_df
  )
}


############################################################
# 9. Run analysis
############################################################

df_raw <- read_excel(input_file)
df <- prepare_data(df_raw)
df <- add_all_baselines(df, oct_vars)

cat("\nData imported and prepared.\n")
cat("Rows:", nrow(df), "\n")
cat("Patients:", n_distinct(df$ID), "\n\n")

overview_table <- make_overview_table(df)
dataset_summary_full <- make_dataset_summary(df, label = "Full dataset")

cat("\nOverview table:\n")
print(overview_table, width = Inf)

cat("\nFull dataset summary:\n")
print(dataset_summary_full, width = Inf)


############################################################
# 10. Main reported analyses
############################################################

results_original_full <- run_original_model_table(
  df,
  oct_vars,
  label = "Original model - full dataset"
)

results_baseline_full <- run_baseline_adjusted_table(
  df,
  oct_vars,
  label = "Baseline-adjusted model - full dataset"
)

results_baseline_interaction_full <- run_baseline_interaction_adjusted_table(
  df,
  oct_vars,
  label = "Baseline-interaction-adjusted model - full dataset"
)

results_percentage_full <- run_percentage_model_table(
  df,
  oct_vars,
  label = "Percentage-normalized model - full dataset"
)

cat("\nBaseline-adjusted model results:\n")
print(results_baseline_full, width = Inf)


############################################################
# 11. Fixed 95% and 90% YSO-window sensitivity datasets
############################################################

ahsct_yso_window <- df %>%
  filter(aHSCT == "yes", !is.na(YSO)) %>%
  summarise(
    YSO_low_95 = quantile(YSO, probs = 0.025, na.rm = TRUE),
    YSO_high_95 = quantile(YSO, probs = 0.975, na.rm = TRUE),
    YSO_low_90 = quantile(YSO, probs = 0.05, na.rm = TRUE),
    YSO_high_90 = quantile(YSO, probs = 0.95, na.rm = TRUE),
    YSO_min = min(YSO, na.rm = TRUE),
    YSO_max = max(YSO, na.rm = TRUE)
  )

df_restricted_95 <- df %>%
  filter(
    aHSCT == "yes" |
      (aHSCT == "no" &
         YSO >= ahsct_yso_window$YSO_low_95 &
         YSO <= ahsct_yso_window$YSO_high_95)
  )

df_restricted_90 <- df %>%
  filter(
    aHSCT == "yes" |
      (aHSCT == "no" &
         YSO >= ahsct_yso_window$YSO_low_90 &
         YSO <= ahsct_yso_window$YSO_high_90)
  )

dataset_summary_restricted_95 <- make_dataset_summary(
  df_restricted_95,
  label = "Control restricted to 95% aHSCT YSO window"
)

dataset_summary_restricted_90 <- make_dataset_summary(
  df_restricted_90,
  label = "Control restricted to 90% aHSCT YSO window"
)

results_baseline_restricted_95 <- run_baseline_adjusted_table(
  df_restricted_95,
  oct_vars,
  label = "Baseline-adjusted model - restricted 95% control YSO window"
)

results_baseline_restricted_90 <- run_baseline_adjusted_table(
  df_restricted_90,
  oct_vars,
  label = "Baseline-adjusted model - restricted 90% control YSO window"
)


############################################################
# 12. Baseline confounder check
############################################################

baseline_confounder_full <- run_baseline_confounder_check(
  df,
  oct_vars,
  dataset_label = "full dataset"
)

baseline_confounder_restricted_95 <- run_baseline_confounder_check(
  df_restricted_95,
  oct_vars,
  dataset_label = "restricted 95% control YSO window"
)

baseline_confounder_results <- bind_rows(
  baseline_confounder_full,
  baseline_confounder_restricted_95
)

baseline_confounder_concise_full <- baseline_confounder_results %>%
  filter(Dataset == "full dataset") %>%
  transmute(
    Layer,
    `Original difference` = round(aHSCT_slope_diff_original, 3),
    `p original` = round(P_aHSCT_slope_diff_original, 3),
    `AIC original` = round(AIC_original, 3),
    `Baseline-adjusted difference` = round(aHSCT_slope_diff_plus_baseline, 3),
    `p baseline-adjusted` = round(P_aHSCT_slope_diff_plus_baseline, 3),
    `p fit improvement: original vs baseline-adjusted` =
      signif(LRT_p_original_vs_plus_baseline, 3),
    `AIC baseline-adjusted` = round(AIC_plus_baseline, 3),
    `Interaction-adjusted difference` =
      round(aHSCT_slope_diff_plus_baseline_and_YSOxb, 3),
    `p interaction-adjusted` =
      round(P_aHSCT_slope_diff_plus_baseline_and_YSOxb, 3),
    `p fit improvement: baseline-adjusted vs interaction-adjusted` =
      signif(LRT_p_plus_baseline_vs_plus_baseline_and_YSOxb, 3),
    `AIC interaction-adjusted` = round(AIC_plus_baseline_and_YSOxb, 3)
  )


############################################################
# 13. Progressive YSO-window restriction sensitivity
############################################################

restriction_analysis <- run_restriction_window_analysis(df, oct_vars)

restriction_results_concise <- restriction_analysis$results %>%
  select(
    Dataset,
    Restriction_percent,
    Layer,
    YSO_low,
    YSO_high,
    Slope_aHSCT_No,
    SE_aHSCT_No,
    Slope_aHSCT_Yes,
    SE_aHSCT_Yes,
    Slope_Difference_Yes_minus_No,
    SE_Difference,
    Diff_CI95_low,
    Diff_CI95_high,
    Interaction_P_Value_LRT,
    AIC_ML,
    BIC_ML,
    R2_conditional_REML,
    R2_marginal_REML
  ) %>%
  arrange(Dataset, Layer)

restriction_coverage_compact <- restriction_analysis$coverage %>%
  transmute(
    Dataset,
    `YSO interval (years)` = YSO_interval,
    `aHSCT measurements retained (%)` = round(aHSCT_rows_retained_pct, 1),
    `Control measurements retained (n)` = Control_rows_in_window,
    `Control measurements retained (%)` = round(Control_rows_retained_pct, 1),
    `Control patients retained (n)` = Control_patients_in_window,
    `Control patients retained (%)` = round(Control_patients_retained_pct, 1),
    `Control eyes retained (n)` = Control_eyes_in_window,
    `Control eyes retained (%)` = round(Control_eyes_retained_pct, 1)
  ) %>%
  arrange(Dataset)

supp_table_restriction_minimal <- restriction_analysis$augmented_summary %>%
  transmute(
    Dataset,
    Cohort,
    `YSO interval (y)` = YSO_interval,
    `N pts` = N_patients,
    `N eyes` = N_eyes,
    `N rows` = N_rows,
    `GCIPL non-NA` = N_rows_GCIPL_nonNA,
    `pRNFL-G non-NA` = N_rows_pRNFLG_nonNA,
    `Mean FU/patient (y)` = round(Mean_followup_span_YSO_patient, 2),
    `Mean FU/eye (y)` = round(Mean_followup_span_YSO_eye, 2),
    `Control rows kept (%)` =
      ifelse(Cohort == "Control", round(Control_rows_retained_pct, 1), NA),
    `Control patients kept (%)` =
      ifelse(Cohort == "Control", round(Control_patients_retained_pct, 1), NA),
    `Control eyes kept (%)` =
      ifelse(Cohort == "Control", round(Control_eyes_retained_pct, 1), NA)
  ) %>%
  arrange(Dataset, Cohort)


############################################################
# 14. Figures
############################################################

figure2_outputs <- plot_main_figure2(
  df = df,
  vars = oct_vars,
  out_dir = file.path(figure_dir, "Figure2")
)

percentage_sensitivity_plot <- plot_percentage_sensitivity(
  results = results_percentage_full,
  out_dir = file.path(figure_dir, "sensitivity")
)

restriction_window_plot <- plot_restriction_window_sensitivity(
  results = restriction_analysis$results,
  dataset_order = restriction_analysis$dataset_order,
  out_dir = file.path(figure_dir, "sensitivity")
)


############################################################
# 15. Export tables
############################################################

all_model_results <- bind_rows(
  results_original_full,
  results_baseline_full,
  results_baseline_interaction_full,
  results_percentage_full,
  results_baseline_restricted_95,
  results_baseline_restricted_90
)

all_dataset_summaries <- bind_rows(
  dataset_summary_full,
  dataset_summary_restricted_95,
  dataset_summary_restricted_90
)

wb <- createWorkbook()

addWorksheet(wb, "overview")
writeData(wb, "overview", overview_table)

addWorksheet(wb, "dataset_summaries")
writeData(wb, "dataset_summaries", all_dataset_summaries)

addWorksheet(wb, "all_model_results")
writeData(wb, "all_model_results", all_model_results)

addWorksheet(wb, "baseline_confounder")
writeData(wb, "baseline_confounder", baseline_confounder_results)

addWorksheet(wb, "baseline_confounder_concise")
writeData(wb, "baseline_confounder_concise", baseline_confounder_concise_full)

addWorksheet(wb, "restriction_windows")
writeData(wb, "restriction_windows", restriction_analysis$analysis_windows)

addWorksheet(wb, "restriction_results")
writeData(wb, "restriction_results", restriction_results_concise)

addWorksheet(wb, "restriction_coverage")
writeData(wb, "restriction_coverage", restriction_coverage_compact)

addWorksheet(wb, "restriction_summary_min")
writeData(wb, "restriction_summary_min", supp_table_restriction_minimal)

addWorksheet(wb, "figure2_counts")
writeData(wb, "figure2_counts", figure2_outputs$summary_counts)

saveWorkbook(
  wb,
  file.path(table_dir, "manuscript_analysis_outputs.xlsx"),
  overwrite = TRUE
)

cat("\nAnalysis complete.\n")
cat("Tables saved to: ", file.path(table_dir, "manuscript_analysis_outputs.xlsx"), "\n", sep = "")
cat("Figures saved to: ", figure_dir, "\n", sep = "")



############################################################
# Appendix: Figure 2 model statistics for figure legend
############################################################

make_figure2_lrt_stats <- function(df, vars) {
  
  dplyr::bind_rows(lapply(vars, function(var) {
    
    baseline_var <- paste0("baseline_", var)
    
    df_var <- df %>%
      dplyr::filter(
        !is.na(.data[[var]]),
        !is.na(.data[[baseline_var]]),
        !is.na(YSO),
        !is.na(aHSCT),
        !is.na(Sex),
        !is.na(AAO),
        !is.na(EDSSmax)
      )
    
    full_formula <- as.formula(
      paste(
        var,
        "~ YSO * aHSCT +",
        baseline_var,
        "+ Sex + AAO + EDSSmax + (1 | ID)"
      )
    )
    
    reduced_formula <- as.formula(
      paste(
        var,
        "~ YSO + aHSCT +",
        baseline_var,
        "+ Sex + AAO + EDSSmax + (1 | ID)"
      )
    )
    
    full_model_ml <- lme4::lmer(
      full_formula,
      data = df_var,
      REML = FALSE,
      na.action = na.exclude
    )
    
    reduced_model_ml <- lme4::lmer(
      reduced_formula,
      data = df_var,
      REML = FALSE,
      na.action = na.exclude
    )
    
    lrt <- anova(reduced_model_ml, full_model_ml)
    
    chi_sq <- lrt$Chisq[2]
    df_lrt <- lrt$Df[2]
    p_val  <- lrt$`Pr(>Chisq)`[2]
    
    tibble::tibble(
      Variable = var,
      Layer = clean_layer_name(var),
      N_rows = nrow(df_var),
      N_patients = dplyr::n_distinct(df_var$ID),
      N_eyes = df_var %>% dplyr::distinct(ID, Eye) %>% nrow(),
      Test = "LMM likelihood-ratio test",
      Compared_effect = "YSO:aHSCT interaction",
      Chi_square = chi_sq,
      df = df_lrt,
      p_value = p_val,
      Legend_text = paste0(
        clean_layer_name(var),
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
  }))
}

figure2_lrt_stats <- make_figure2_lrt_stats(
  df = df,
  vars = oct_vars
)

cat("\nFigure 2 model statistics:\n")
print(figure2_lrt_stats, width = Inf)

cat("\nCopy-paste for Figure 2 legend:\n")
cat(paste(figure2_lrt_stats$Legend_text, collapse = "; "))
cat("\n")

openxlsx::write.xlsx(
  figure2_lrt_stats,
  file = file.path(table_dir, "figure2_lrt_statistics_for_legend.xlsx"),
  overwrite = TRUE
)
