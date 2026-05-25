###############################################################################
# Analysis module: 05 edss ordinal outcomes
###############################################################################

###############################################################################
# EDSS outcomes after aHSCT. 
#
# Purpose:
#   1. Fit primary ordinal mixed-effects models (CLMM) for post-aHSCT EDSS.
#   2. Provide robustness analyses (bootstrap + leave-one-patient-out).
#   3. Produce clean reviewer-facing summary tables.
#   4. Generate submission-quality expected-versus-observed EDSS figures for
#      the exploratory mean-split INL models in RRMS and Progressive MS.
#   5. Save all outputs under results/edss_ordinal_outcomes.
###############################################################################

###############################################################################
# 1. Settings
###############################################################################

input_file <- file.path("data", "data7.xlsx")

output_dir <- file.path("results", "edss_ordinal_outcomes")
table_dir  <- file.path(output_dir, "tables")
figure_dir <- file.path(output_dir, "figures")

inl_figure_dir <- file.path(figure_dir, "inl_expected_observed")
rrms_figure_dir <- file.path(inl_figure_dir, "rrms")
pms_figure_dir  <- file.path(inl_figure_dir, "progressive")
combined_figure_dir <- file.path(inl_figure_dir, "combined")

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rrms_figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pms_figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(combined_figure_dir, recursive = TRUE, showWarnings = FALSE)

# Primary CLMM settings
subtype_levels <- c("RRMS", "Progressive MS")
oct_vars_primary <- c("GCIPLavg", "RNFLGavg", "RNFLTavg", "RNFLPMBavg", "INLavg", "INLtoGCIPLratio")
oct_vars_robustness <- c("RNFLGavg", "RNFLTavg", "RNFLPMBavg", "GCIPLavg", "INLavg")

# Robustness settings
bootstrap_B <- 500
bootstrap_seed <- 123

# CLMM optimizer settings
clmm_maxIter <- 100
clmm_gradTol <- 1e-3
clmm_nAGQ <- 1
clmm_link <- "logit"

# Plot settings
mean_split_plot_var <- "INLavg"
mean_split_plot_title_map <- c(
  "RRMS" = "Relapsing-Remitting Multiple Sclerosis",
  "Progressive MS" = "Progressive Multiple Sclerosis"
)
mean_split_plot_y_limits <- list(
  "RRMS" = c(1, 6),
  "Progressive MS" = c(2, 8)
)
mean_split_colors <- c(
  "Above Group Mean" = "#1f78b4",
  "Below Group Mean" = "#e66101"
)

variable_name_map <- c(
  "GCIPLavg" = "GCIPL",
  "RNFLGavg" = "pRNFL-G",
  "RNFLTavg" = "pRNFL-T",
  "RNFLPMBavg" = "pRNFL-PMB",
  "INLavg" = "INL",
  "INLtoGCIPLratio" = "INL/GCIPL ratio"
)

###############################################################################
# 2. Packages
###############################################################################

required_packages <- c(
  "readxl", "dplyr", "tidyr", "tibble", "purrr",
  "ordinal", "openxlsx", "ggplot2", "ggeffects",
  "cowplot", "magick", "svglite"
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
  library(ordinal)
  library(openxlsx)
  library(ggplot2)
  library(ggeffects)
  library(cowplot)
  library(magick)
  library(svglite)
})

###############################################################################
# 3. General helpers
###############################################################################

clean_variable_name <- function(x) {
  dplyr::recode(x, !!!variable_name_map)
}

format_p <- function(p, prefix = "p = ") {
  ifelse(
    is.na(p),
    paste0(prefix, "NA"),
    ifelse(p < 0.001, paste0(prefix, "<0.001"), paste0(prefix, sprintf("%.3f", p)))
  )
}

save_plot_all_formats <- function(plot_obj, filename_stem, out_dir,
                                  width, height, units = "cm", dpi = 600) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(out_dir, paste0(filename_stem, ".png")), plot_obj,
         width = width, height = height, units = units, dpi = dpi)
  ggsave(file.path(out_dir, paste0(filename_stem, ".tiff")), plot_obj,
         width = width, height = height, units = units, dpi = dpi, compression = "lzw")
  ggsave(file.path(out_dir, paste0(filename_stem, ".pdf")), plot_obj,
         width = width, height = height, units = units, dpi = dpi)
  ggsave(file.path(out_dir, paste0(filename_stem, ".svg")), plot_obj,
         width = width, height = height, units = units, dpi = dpi)
}

combine_saved_panels <- function(file_paths, labels, output_stem, out_dir,
                                 width, height, units = "cm", dpi = 600) {
  plot_grobs <- lapply(file_paths, function(fp) {
    cowplot::ggdraw() + cowplot::draw_image(magick::image_read(fp))
  })
  
  labeled_grobs <- Map(function(plot_obj, label) {
    plot_obj + cowplot::draw_label(
      label,
      x = 0.02,
      y = 0.98,
      hjust = 0,
      vjust = 1,
      size = 20,
      fontface = "bold"
    )
  }, plot_grobs, labels)
  
  combined <- cowplot::plot_grid(plotlist = labeled_grobs, ncol = 2) +
    theme(plot.background = element_rect(fill = "white", color = NA))
  
  save_plot_all_formats(combined, output_stem, out_dir,
                        width = width, height = height, units = units, dpi = dpi)
  combined
}

prepare_edss_data <- function(df) {
  required_cols <- c(
    "Patient", "Subtyope", "daysedss", "EDSS",
    "EDSS_Pretreatment", "Age_at_transplantation",
    "TimeEMtoTransplantation", "RNFLGavg", "GCIPLavg",
    "RNFLTavg", "RNFLPMBavg", "INLavg", "INLtoGCIPLratio"
  )
  
  missing_cols <- setdiff(required_cols, names(df))
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }
  
  df %>%
    mutate(
      Patient = as.factor(Patient),
      subtype = factor(
        ifelse(Subtyope %in% c("PPMS", "SPMS"), "Progressive MS", "RRMS"),
        levels = subtype_levels
      )
    )
}

make_post_edss_data <- function(df) {
  df %>%
    filter(daysedss > 0) %>%
    filter(!is.na(EDSS), !is.na(daysedss)) %>%
    mutate(
      yearsedss = daysedss / 365,
      Age_at_transplantation = as.numeric(scale(Age_at_transplantation)),
      TimeEMtoTransplantation = as.numeric(scale(TimeEMtoTransplantation)),
      EDSS = factor(EDSS, ordered = TRUE)
    )
}

make_analysis_data <- function(df, subtype_label, oct_var) {
  df %>%
    filter(subtype == subtype_label) %>%
    filter(
      !is.na(EDSS),
      !is.na(EDSS_Pretreatment),
      !is.na(Age_at_transplantation),
      !is.na(.data[[oct_var]]),
      !is.na(yearsedss),
      !is.na(Patient)
    ) %>%
    droplevels()
}

make_primary_formula <- function(oct_var) {
  as.formula(
    paste0(
      "EDSS ~ EDSS_Pretreatment + Age_at_transplantation + ",
      oct_var, " + yearsedss + ", oct_var, ":yearsedss + (1 | Patient)"
    )
  )
}

make_primary_reduced_formula <- function(oct_var) {
  as.formula(
    paste0(
      "EDSS ~ EDSS_Pretreatment + Age_at_transplantation + ",
      oct_var, " + yearsedss + (1 | Patient)"
    )
  )
}

safe_fit_clmm <- function(formula, data, hess = TRUE) {
  warning_messages <- character(0)
  
  fit <- withCallingHandlers(
    tryCatch(
      clmm(
        formula = formula,
        data = data,
        link = clmm_link,
        Hess = hess,
        nAGQ = clmm_nAGQ,
        control = clmm.control(
          maxIter = clmm_maxIter,
          gradTol = clmm_gradTol
        )
      ),
      error = function(e) e
    ),
    warning = function(w) {
      warning_messages <<- c(warning_messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  
  list(
    fit = fit,
    warnings = unique(warning_messages)
  )
}

get_interaction_term <- function(oct_var) {
  paste0(oct_var, ":yearsedss")
}

extract_primary_stats <- function(model, oct_var) {
  coef_tab <- summary(model)$coefficients
  interaction_term <- get_interaction_term(oct_var)
  
  if (!(interaction_term %in% rownames(coef_tab))) {
    return(tibble(
      Estimate_OCT_var = NA_real_,
      Std_Error_OCT_var = NA_real_,
      Estimate_yearsedss = NA_real_,
      Std_Error_yearsedss = NA_real_,
      Estimate_Interaction = NA_real_,
      Std_Error_Interaction = NA_real_,
      Wald_p = NA_real_,
      Wald_OR = NA_real_,
      Wald_CI_low = NA_real_,
      Wald_CI_high = NA_real_
    ))
  }
  
  beta_oct <- if (oct_var %in% rownames(coef_tab)) coef_tab[oct_var, "Estimate"] else NA_real_
  se_oct <- if (oct_var %in% rownames(coef_tab)) coef_tab[oct_var, "Std. Error"] else NA_real_
  beta_time <- if ("yearsedss" %in% rownames(coef_tab)) coef_tab["yearsedss", "Estimate"] else NA_real_
  se_time <- if ("yearsedss" %in% rownames(coef_tab)) coef_tab["yearsedss", "Std. Error"] else NA_real_
  
  beta_int <- coef_tab[interaction_term, "Estimate"]
  se_int <- coef_tab[interaction_term, "Std. Error"]
  p_int <- coef_tab[interaction_term, "Pr(>|z|)"]
  
  tibble(
    Estimate_OCT_var = beta_oct,
    Std_Error_OCT_var = se_oct,
    Estimate_yearsedss = beta_time,
    Std_Error_yearsedss = se_time,
    Estimate_Interaction = beta_int,
    Std_Error_Interaction = se_int,
    Wald_p = p_int,
    Wald_OR = exp(beta_int),
    Wald_CI_low = exp(beta_int - 1.96 * se_int),
    Wald_CI_high = exp(beta_int + 1.96 * se_int)
  )
}

get_clmm_condH_from_Hessian <- function(model) {
  if (!("Hessian" %in% names(model))) return(NA_real_)
  H <- model$Hessian
  if (is.null(H) || !is.matrix(H)) return(NA_real_)
  
  eig <- tryCatch(
    eigen(H, symmetric = TRUE, only.values = TRUE)$values,
    error = function(e) NA_real_
  )
  
  if (all(is.na(eig))) return(NA_real_)
  eig_abs <- abs(eig)
  eig_abs <- eig_abs[eig_abs > .Machine$double.eps]
  if (length(eig_abs) == 0) return(NA_real_)
  
  max(eig_abs) / min(eig_abs)
}

extract_diagnostics <- function(model, data, warning_messages = character(0)) {
  edss_counts <- data %>%
    count(EDSS, name = "N") %>%
    mutate(txt = paste0(as.character(EDSS), ":", N))
  
  V <- tryCatch(vcov(model), error = function(e) NULL)
  
  tibble(
    N_rows = nrow(data),
    N_patients = n_distinct(data$Patient),
    N_EDSS_categories = n_distinct(data$EDSS),
    EDSS_distribution = paste(edss_counts$txt, collapse = "; "),
    AIC = AIC(model),
    logLik = as.numeric(logLik(model)),
    Hessian_condition_number = get_clmm_condH_from_Hessian(model),
    VCOV_all_finite = if (!is.null(V)) all(is.finite(V)) else FALSE,
    Min_VCOV_eigenvalue = if (!is.null(V)) {
      tryCatch(min(eigen(V, symmetric = TRUE, only.values = TRUE)$values), error = function(e) NA_real_)
    } else {
      NA_real_
    },
    N_warnings = length(warning_messages),
    Warning_messages = ifelse(length(warning_messages) == 0, NA_character_, paste(warning_messages, collapse = " | "))
  )
}

bootstrap_clmm_interaction <- function(data, formula, interaction_term, B = 500, seed = 123) {
  set.seed(seed)
  patient_ids <- unique(data$Patient)
  
  boot_beta <- replicate(B, {
    sampled_ids <- sample(patient_ids, size = length(patient_ids), replace = TRUE)
    
    boot_data <- bind_rows(lapply(seq_along(sampled_ids), function(i) {
      pid <- sampled_ids[i]
      tmp <- data %>% filter(Patient == pid)
      tmp$Patient <- factor(paste0("boot_", i, "_", as.character(tmp$Patient)))
      tmp
    }))
    
    fit_obj <- safe_fit_clmm(formula, boot_data, hess = FALSE)
    fit <- fit_obj$fit
    
    if (inherits(fit, "error")) return(NA_real_)
    
    coef_tab <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
    if (is.null(coef_tab)) return(NA_real_)
    if (!(interaction_term %in% rownames(coef_tab))) return(NA_real_)
    
    coef_tab[interaction_term, "Estimate"]
  })
  
  boot_beta <- boot_beta[!is.na(boot_beta)]
  
  tibble(
    N_boot_requested = B,
    N_boot_success = length(boot_beta),
    Bootstrap_beta_median = if (length(boot_beta) > 0) median(boot_beta) else NA_real_,
    Bootstrap_OR_median = if (length(boot_beta) > 0) exp(median(boot_beta)) else NA_real_,
    Bootstrap_CI_low = if (length(boot_beta) > 0) exp(quantile(boot_beta, 0.025)) else NA_real_,
    Bootstrap_CI_high = if (length(boot_beta) > 0) exp(quantile(boot_beta, 0.975)) else NA_real_
  )
}

leave_one_patient_out_clmm <- function(data, formula, interaction_term) {
  patient_ids <- unique(data$Patient)
  
  loo_results <- bind_rows(lapply(patient_ids, function(pid) {
    d <- data %>% filter(Patient != pid)
    fit_obj <- safe_fit_clmm(formula, d, hess = TRUE)
    fit <- fit_obj$fit
    
    if (inherits(fit, "error")) {
      return(tibble(
        Left_out_patient = as.character(pid),
        Beta = NA_real_,
        OR = NA_real_,
        P_value = NA_real_
      ))
    }
    
    coef_tab <- summary(fit)$coefficients
    if (!(interaction_term %in% rownames(coef_tab))) {
      return(tibble(
        Left_out_patient = as.character(pid),
        Beta = NA_real_,
        OR = NA_real_,
        P_value = NA_real_
      ))
    }
    
    beta <- coef_tab[interaction_term, "Estimate"]
    pval <- coef_tab[interaction_term, "Pr(>|z|)"]
    
    tibble(
      Left_out_patient = as.character(pid),
      Beta = beta,
      OR = exp(beta),
      P_value = pval
    )
  }))
  
  loo_summary <- loo_results %>%
    summarise(
      N_LOPO_success = sum(!is.na(OR)),
      LOPO_OR_min = ifelse(sum(!is.na(OR)) > 0, min(OR, na.rm = TRUE), NA_real_),
      LOPO_OR_median = ifelse(sum(!is.na(OR)) > 0, median(OR, na.rm = TRUE), NA_real_),
      LOPO_OR_max = ifelse(sum(!is.na(OR)) > 0, max(OR, na.rm = TRUE), NA_real_),
      LOPO_direction_reversal = ifelse(
        sum(!is.na(Beta)) == 0,
        NA_character_,
        ifelse(min(Beta, na.rm = TRUE) < 0 & max(Beta, na.rm = TRUE) > 0, "Yes", "No")
      ),
      LOPO_significant_models = sum(P_value < 0.05, na.rm = TRUE),
      LOPO_non_significant_models = sum(P_value >= 0.05, na.rm = TRUE)
    )
  
  list(
    loo_results = loo_results,
    loo_summary = loo_summary
  )
}

run_primary_model <- function(df, subtype_label, oct_var) {
  data_sub <- make_analysis_data(df, subtype_label, oct_var)
  full_formula <- make_primary_formula(oct_var)
  reduced_formula <- make_primary_reduced_formula(oct_var)
  interaction_term <- get_interaction_term(oct_var)
  
  full_obj <- safe_fit_clmm(full_formula, data_sub, hess = TRUE)
  reduced_obj <- safe_fit_clmm(reduced_formula, data_sub, hess = TRUE)
  
  if (inherits(full_obj$fit, "error") || inherits(reduced_obj$fit, "error")) {
    return(list(
      main_summary = tibble(
        Subtype = subtype_label,
        Variable = oct_var,
        Layer = clean_variable_name(oct_var),
        Fit_success = FALSE,
        Fit_error = paste(
          c(
            if (inherits(full_obj$fit, "error")) paste0("Full: ", full_obj$fit$message) else NULL,
            if (inherits(reduced_obj$fit, "error")) paste0("Reduced: ", reduced_obj$fit$message) else NULL
          ),
          collapse = " | "
        )
      ),
      loo_results = NULL,
      full_model = NULL
    ))
  }
  
  full_fit <- full_obj$fit
  reduced_fit <- reduced_obj$fit
  lrt <- anova(reduced_fit, full_fit)
  
  stats_tbl <- extract_primary_stats(full_fit, oct_var)
  diag_tbl <- extract_diagnostics(full_fit, data_sub, warning_messages = full_obj$warnings)
  boot_tbl <- bootstrap_clmm_interaction(
    data = data_sub,
    formula = full_formula,
    interaction_term = interaction_term,
    B = bootstrap_B,
    seed = bootstrap_seed
  )
  lopo_obj <- leave_one_patient_out_clmm(
    data = data_sub,
    formula = full_formula,
    interaction_term = interaction_term
  )
  
  main_summary <- bind_cols(
    tibble(
      Subtype = subtype_label,
      Variable = oct_var,
      Layer = clean_variable_name(oct_var),
      Fit_success = TRUE
    ),
    diag_tbl,
    stats_tbl,
    tibble(
      LRT_Chi_square = lrt$Chisq[2],
      LRT_df = lrt$Df[2],
      LRT_p = lrt$`Pr(>Chisq)`[2]
    ),
    boot_tbl,
    lopo_obj$loo_summary
  )
  
  list(
    main_summary = main_summary,
    loo_results = lopo_obj$loo_results,
    full_model = full_fit,
    reduced_model = reduced_fit,
    full_warnings = full_obj$warnings
  )
}

# Mean-split exploratory analysis helpers -------------------------------------

make_mean_split_data <- function(df, subtype_label, oct_var) {
  data_subset <- df %>%
    filter(subtype == subtype_label) %>%
    filter(!is.na(.data[[oct_var]]), !is.na(EDSS), !is.na(yearsedss), !is.na(Patient)) %>%
    droplevels()
  
  mean_val <- mean(data_subset[[oct_var]], na.rm = TRUE)
  
  data_subset <- data_subset %>%
    mutate(
      Group = factor(ifelse(.data[[oct_var]] >= mean_val, "Above", "Below")),
      Group = relevel(Group, ref = "Below")
    )
  
  list(
    data = data_subset,
    mean_value = mean_val
  )
}

make_mean_split_formula <- function() {
  EDSS ~ Group * yearsedss + (1 | Patient)
}

run_mean_split_model <- function(df, subtype_label, oct_var) {
  prep <- make_mean_split_data(df, subtype_label, oct_var)
  data_subset <- prep$data
  mean_val <- prep$mean_value
  
  if (nrow(data_subset) == 0 || any(table(data_subset$Group) < 5)) {
    return(list(
      summary = tibble(
        Subtype = subtype_label,
        Variable = oct_var,
        Layer = clean_variable_name(oct_var),
        Mean_Value = mean_val,
        Fit_success = FALSE,
        Fit_error = "Insufficient observations per group"
      ),
      model = NULL,
      data = data_subset
    ))
  }
  
  fit_obj <- safe_fit_clmm(make_mean_split_formula(), data_subset, hess = TRUE)
  fit <- fit_obj$fit
  
  if (inherits(fit, "error")) {
    return(list(
      summary = tibble(
        Subtype = subtype_label,
        Variable = oct_var,
        Layer = clean_variable_name(oct_var),
        Mean_Value = mean_val,
        Fit_success = FALSE,
        Fit_error = fit$message
      ),
      model = NULL,
      data = data_subset
    ))
  }
  
  coef_tab <- summary(fit)$coefficients
  group_term <- "GroupAbove"
  interaction_term <- "GroupAbove:yearsedss"
  
  summary_tbl <- tibble(
    Subtype = subtype_label,
    Variable = oct_var,
    Layer = clean_variable_name(oct_var),
    Mean_Value = mean_val,
    N_rows = nrow(data_subset),
    N_patients = n_distinct(data_subset$Patient),
    Estimate_GroupAbove = if (group_term %in% rownames(coef_tab)) coef_tab[group_term, "Estimate"] else NA_real_,
    Std_Error_GroupAbove = if (group_term %in% rownames(coef_tab)) coef_tab[group_term, "Std. Error"] else NA_real_,
    Estimate_yearsedss = if ("yearsedss" %in% rownames(coef_tab)) coef_tab["yearsedss", "Estimate"] else NA_real_,
    Std_Error_yearsedss = if ("yearsedss" %in% rownames(coef_tab)) coef_tab["yearsedss", "Std. Error"] else NA_real_,
    Estimate_Interaction_Above = if (interaction_term %in% rownames(coef_tab)) coef_tab[interaction_term, "Estimate"] else NA_real_,
    Std_Error_Interaction = if (interaction_term %in% rownames(coef_tab)) coef_tab[interaction_term, "Std. Error"] else NA_real_,
    Wald_p = if (interaction_term %in% rownames(coef_tab)) coef_tab[interaction_term, "Pr(>|z|)"] else NA_real_,
    AIC = AIC(fit),
    Odds_Ratio_Interaction = if (interaction_term %in% rownames(coef_tab)) exp(coef_tab[interaction_term, "Estimate"]) else NA_real_,
    CI_Lower = if (interaction_term %in% rownames(coef_tab)) exp(coef_tab[interaction_term, "Estimate"] - 1.96 * coef_tab[interaction_term, "Std. Error"]) else NA_real_,
    CI_Upper = if (interaction_term %in% rownames(coef_tab)) exp(coef_tab[interaction_term, "Estimate"] + 1.96 * coef_tab[interaction_term, "Std. Error"]) else NA_real_,
    Fit_success = TRUE,
    Fit_error = NA_character_
  )
  
  list(
    summary = summary_tbl,
    model = fit,
    data = data_subset
  )
}

make_expected_observed_plot <- function(model, data_actual, subtype_label, figure_out_dir) {
  pred_df <- ggeffects::ggpredict(model, terms = c("yearsedss [0:5 by=0.1]", "Group"))
  
  pred_df$category <- as.numeric(as.character(pred_df$response.level))
  pred_df$group <- factor(
    pred_df$group,
    levels = c("Above", "Below"),
    labels = c("Above Group Mean", "Below Group Mean")
  )
  
  expected_df <- pred_df %>%
    group_by(x, group) %>%
    summarise(Expected_EDSS = sum(predicted * category), .groups = "drop")
  
  data_actual <- data_actual %>%
    mutate(
      Group = factor(Group, levels = c("Above", "Below"), labels = c("Above Group Mean", "Below Group Mean")),
      EDSS_numeric = as.numeric(as.character(EDSS))
    )
  
  y_limits <- mean_split_plot_y_limits[[subtype_label]]
  
  p <- ggplot() +
    geom_line(data = expected_df,
              aes(x = x, y = Expected_EDSS, color = group),
              linewidth = 2) +
    geom_line(data = data_actual,
              aes(x = yearsedss, y = EDSS_numeric, group = Patient, color = Group),
              linewidth = 0.8, alpha = 0.25) +
    geom_point(data = data_actual,
               aes(x = yearsedss, y = EDSS_numeric, color = Group),
               size = 1.6, alpha = 0.6) +
    labs(
      x = "Years Since Transplantation",
      y = "EDSS",
      color = "INL",
      title = mean_split_plot_title_map[[subtype_label]]
    ) +
    coord_cartesian(xlim = c(0, 3.5), ylim = y_limits) +
    scale_x_continuous(
      breaks = seq(0, 3.5, 0.5),
      minor_breaks = seq(0, 3.5, 0.25),
      expand = c(0, 0)
    ) +
    scale_y_continuous(breaks = seq(y_limits[1], y_limits[2], 0.5)) +
    scale_color_manual(values = mean_split_colors) +
    theme_minimal(base_size = 18) +
    theme(
      plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 18, face = "bold"),
      axis.text = element_text(size = 18),
      legend.title = element_text(size = 18, face = "bold"),
      legend.text = element_text(size = 18),
      legend.position = "right",
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.ticks.length = unit(0.25, "cm"),
      axis.ticks = element_line(color = "black"),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      axis.line = element_line(color = "black", linewidth = 0.8)
    ) +
    guides(color = guide_legend(title.position = "top", title.hjust = 0.5))
  
  file_stem <- if (subtype_label == "RRMS") {
    "Expected_vs_Observed_EDSS_RRMS"
  } else {
    "Expected_vs_Observed_EDSS_PMS"
  }
  
  save_plot_all_formats(p, file_stem, figure_out_dir, width = 15, height = 6, units = "in", dpi = 600)
  
  list(
    plot = p,
    expected_df = expected_df,
    predicted_probabilities = pred_df
  )
}

###############################################################################
# 4. Load data
###############################################################################

complete_data <- readxl::read_excel(input_file) %>%
  prepare_edss_data()

edss_postTP <- make_post_edss_data(complete_data)

cat("\nData loaded.\n")
cat("Rows in full EDSS dataset:", nrow(complete_data), "\n")
cat("Rows in post-aHSCT EDSS dataset:", nrow(edss_postTP), "\n")
cat("Patients in post-aHSCT EDSS dataset:", n_distinct(edss_postTP$Patient), "\n\n")

###############################################################################
# 5. Primary post-aHSCT CLMMs
###############################################################################

primary_results <- list()
primary_models <- list()

for (subtype_label in subtype_levels) {
  for (oct_var in oct_vars_primary) {
    cat("Running primary model:", subtype_label, "-", oct_var, "\n")
    res <- run_primary_model(edss_postTP, subtype_label, oct_var)
    key <- paste(subtype_label, oct_var, sep = "__")
    primary_results[[key]] <- res
    primary_models[[key]] <- res$full_model
  }
}

primary_summary_table <- bind_rows(lapply(primary_results, function(x) x$main_summary))

primary_reviewer_table <- primary_summary_table %>%
  transmute(
    Subtype,
    Variable = Layer,
    `N rows / patients` = ifelse(Fit_success, paste0(N_rows, " / ", N_patients), NA_character_),
    `OR (95% CI)` = ifelse(
      Fit_success,
      paste0(round(Wald_OR, 3), " (", round(Wald_CI_low, 3), " to ", round(Wald_CI_high, 3), ")"),
      NA_character_
    ),
    `Wald p` = ifelse(Fit_success, as.character(signif(Wald_p, 3)), NA_character_),
    `LRT` = ifelse(
      Fit_success,
      paste0("χ²(", LRT_df, ") = ", sprintf("%.2f", LRT_Chi_square), ", ", format_p(LRT_p)),
      NA_character_
    ),
    `Bootstrap OR median (95% CI)` = ifelse(
      Fit_success,
      paste0(round(Bootstrap_OR_median, 3), " (", round(Bootstrap_CI_low, 3), " to ", round(Bootstrap_CI_high, 3), ")"),
      NA_character_
    ),
    `Bootstrap success` = ifelse(Fit_success, paste0(N_boot_success, "/", N_boot_requested), NA_character_),
    `LOPO OR range` = ifelse(Fit_success, paste0(round(LOPO_OR_min, 3), " to ", round(LOPO_OR_max, 3)), NA_character_),
    `LOPO sign reversal` = ifelse(Fit_success, LOPO_direction_reversal, NA_character_),
    `LOPO significant` = ifelse(Fit_success, paste0(LOPO_significant_models, "/", N_LOPO_success), NA_character_),
    `Hessian cond.` = ifelse(Fit_success, as.character(signif(Hessian_condition_number, 3)), NA_character_),
    `Warnings` = ifelse(Fit_success & !is.na(Warning_messages), Warning_messages, "")
  )

primary_diagnostics_table <- primary_summary_table %>%
  select(
    Subtype, Variable, Layer, Fit_success, everything()
  )

primary_lopo_long_table <- bind_rows(
  lapply(names(primary_results), function(nm) {
    x <- primary_results[[nm]]
    if (is.null(x$loo_results)) return(NULL)
    parts <- strsplit(nm, "__")[[1]]
    x$loo_results %>%
      mutate(
        Subtype = parts[1],
        Variable = parts[2],
        Layer = clean_variable_name(parts[2]),
        .before = 1
      )
  })
)

hessian_cond_table <- bind_rows(
  lapply(names(primary_models), function(nm) {
    model_obj <- primary_models[[nm]]
    if (is.null(model_obj)) return(NULL)
    parts <- strsplit(nm, "__")[[1]]
    tibble(
      Subtype = parts[1],
      Variable = parts[2],
      Layer = clean_variable_name(parts[2]),
      Hessian_condition_number = get_clmm_condH_from_Hessian(model_obj)
    )
  })
)

cat("\nPrimary reviewer table:\n")
print(primary_reviewer_table, width = Inf)

###############################################################################
# 6. Exploratory mean-split models for all OCT variables
###############################################################################

mean_split_results <- list()
mean_split_models <- list()
mean_split_data_list <- list()

for (subtype_label in subtype_levels) {
  for (oct_var in oct_vars_primary) {
    cat("Running mean-split model:", subtype_label, "-", oct_var, "\n")
    res <- run_mean_split_model(edss_postTP, subtype_label, oct_var)
    key <- paste(subtype_label, oct_var, sep = "__")
    mean_split_results[[key]] <- res
    mean_split_models[[key]] <- res$model
    mean_split_data_list[[key]] <- res$data
  }
}

mean_split_summary_table <- bind_rows(lapply(mean_split_results, function(x) x$summary))

mean_split_reviewer_table <- mean_split_summary_table %>%
  transmute(
    Subtype,
    Variable = Layer,
    Mean_Value,
    `N rows / patients` = ifelse(Fit_success, paste0(N_rows, " / ", N_patients), NA_character_),
    `Interaction OR (95% CI)` = ifelse(
      Fit_success,
      paste0(round(Odds_Ratio_Interaction, 3), " (", round(CI_Lower, 3), " to ", round(CI_Upper, 3), ")"),
      NA_character_
    ),
    `Wald p` = ifelse(Fit_success, as.character(signif(Wald_p, 3)), NA_character_),
    Fit_success,
    Fit_error
  )

###############################################################################
# 7. Submission figure: expected vs observed EDSS for mean-split INL models
###############################################################################

rrms_key <- paste("RRMS", mean_split_plot_var, sep = "__")
pms_key  <- paste("Progressive MS", mean_split_plot_var, sep = "__")

rrms_plot_output <- NULL
pms_plot_output <- NULL

if (!is.null(mean_split_models[[rrms_key]])) {
  rrms_plot_output <- make_expected_observed_plot(
    model = mean_split_models[[rrms_key]],
    data_actual = mean_split_data_list[[rrms_key]],
    subtype_label = "RRMS",
    figure_out_dir = rrms_figure_dir
  )
}

if (!is.null(mean_split_models[[pms_key]])) {
  pms_plot_output <- make_expected_observed_plot(
    model = mean_split_models[[pms_key]],
    data_actual = mean_split_data_list[[pms_key]],
    subtype_label = "Progressive MS",
    figure_out_dir = pms_figure_dir
  )
}

if (!is.null(rrms_plot_output) && !is.null(pms_plot_output)) {
  combined_file_paths <- c(
    file.path(rrms_figure_dir, "Expected_vs_Observed_EDSS_RRMS.tiff"),
    file.path(pms_figure_dir, "Expected_vs_Observed_EDSS_PMS.tiff")
  )
  
  final_combined_ab <- combine_saved_panels(
    file_paths = combined_file_paths,
    labels = c("a)", "b)"),
    output_stem = "combined_panel_ab",
    out_dir = combined_figure_dir,
    width = 30,
    height = 15,
    units = "cm",
    dpi = 600
  )
}

###############################################################################
# 8. Export tables
###############################################################################

output_excel <- file.path(table_dir, "edss_outcomes_outputs.xlsx")

wb <- createWorkbook()

addWorksheet(wb, "primary_reviewer_summary")
writeData(wb, "primary_reviewer_summary", primary_reviewer_table)

addWorksheet(wb, "primary_full_summary")
writeData(wb, "primary_full_summary", primary_summary_table)

addWorksheet(wb, "primary_lopo_long")
writeData(wb, "primary_lopo_long", primary_lopo_long_table)

addWorksheet(wb, "hessian_condition")
writeData(wb, "hessian_condition", hessian_cond_table)

addWorksheet(wb, "mean_split_reviewer")
writeData(wb, "mean_split_reviewer", mean_split_reviewer_table)

addWorksheet(wb, "mean_split_full")
writeData(wb, "mean_split_full", mean_split_summary_table)

saveWorkbook(wb, output_excel, overwrite = TRUE)

###############################################################################
# 9. Console summary
###############################################################################

cat("\nAnalysis complete.\n")
cat("Tables saved to: ", output_excel, "\n", sep = "")
cat("RRMS INL expected-vs-observed figures saved to: ", rrms_figure_dir, "\n", sep = "")
cat("Progressive MS INL expected-vs-observed figures saved to: ", pms_figure_dir, "\n", sep = "")
cat("Combined INL figure saved to: ", combined_figure_dir, "\n", sep = "")
