###############################################################################
# Analysis module: 03 post ahsct subtypes
###############################################################################

###############################################################################
# Post-aHSCT subtype and timepoint analyses
#
# Purpose:
#   Reproduce the post-transplant subtype analyses, trajectory figure,
#   timepoint boxplots, and associated model statistics for manuscript submission.
###############################################################################


###############################################################################
# 1. Settings
###############################################################################

input_file <- file.path("data", "data3.xlsx")

output_dir <- file.path("results", "post_ahsct_subtypes")
table_dir  <- file.path(output_dir, "tables")
figure_dir <- file.path(output_dir, "figures")

post_figure_dir  <- file.path(figure_dir, "post_subtype_trajectories")
stage_figure_dir <- file.path(figure_dir, "stage_boxplots")

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(post_figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(stage_figure_dir, recursive = TRUE, showWarnings = FALSE)

all_layers <- c("GCL", "INL", "GCIPL", "IPL", "RNFLG", "RNFLT", "RNFLPMB")
figure_layers <- c("RNFLG", "RNFLT", "RNFLPMB", "GCIPL", "INL")
stage_layers <- c("RNFLG", "RNFLT", "RNFLPMB", "GCIPL", "INL")
stage_order <- c("Pretreatment", "M3", "M12", "M24")

layer_name_map <- c(
  "GCL" = "GCL",
  "IPL" = "IPL",
  "INL" = "INL",
  "GCIPL" = "GCIPL",
  "RNFLG" = "pRNFL-G",
  "RNFLT" = "pRNFL-T",
  "RNFLPMB" = "pRNFL-PMB"
)

subtype_colors <- c(
  "RRMS" = "#1b9e69",
  "SPMS" = "#d95f02",
  "PPMS" = "#7570b3"
)


###############################################################################
# 2. Packages
###############################################################################

required_packages <- c(
  "readxl", "dplyr", "tidyr", "tibble", "purrr",
  "ggplot2", "lme4", "lmerTest", "MuMIn", "emmeans",
  "openxlsx", "cowplot", "magick"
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
  library(ggplot2)
  library(lme4)
  library(lmerTest)
  library(MuMIn)
  library(emmeans)
  library(openxlsx)
  library(cowplot)
  library(magick)
})


###############################################################################
# 3. General helpers
###############################################################################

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

safe_coef <- function(coefs, name, default = 0) {
  if (name %in% names(coefs)) unname(coefs[name]) else default
}

prepare_data <- function(df) {
  required_cols <- c(
    "Patient", "side", "Subtype", "Gender", "daysafterTP",
    "Age_at_transplantation", "ONHistory"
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
      ONHistory = as.factor(ONHistory),
      ON_Patient = as.factor(ONHistory)
    )

  if ("PPMS" %in% levels(df$Subtype)) {
    df <- df %>% mutate(Subtype = relevel(Subtype, ref = "PPMS"))
  }

  if ("female" %in% levels(df$Gender)) {
    df <- df %>% mutate(Gender = relevel(Gender, ref = "female"))
  }

  df
}

save_plot_all_formats <- function(plot_obj, filename_stem, out_dir,
                                  width, height, units = "cm", dpi = 300) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(out_dir, paste0(filename_stem, ".png")), plot_obj,
         width = width, height = height, units = units, dpi = dpi)
  ggsave(file.path(out_dir, paste0(filename_stem, ".tiff")), plot_obj,
         width = width, height = height, units = units, dpi = dpi)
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
      y = 1.12,
      hjust = 0,
      vjust = 1,
      size = 26,
      fontface = "bold"
    )
  }, plot_grobs, labels)

  labeled_grobs <- lapply(labeled_grobs, function(grob) {
    grob + theme(plot.margin = margin(70, 10, 0, 10))
  })

  combined <- cowplot::plot_grid(plotlist = labeled_grobs, ncol = 2) +
    theme(plot.background = element_rect(fill = "white", color = NA))

  save_plot_all_formats(combined, output_stem, out_dir, width = width, height = height,
                        units = units, dpi = dpi)
  combined
}


###############################################################################
# 4. Load data and create descriptive summaries
###############################################################################

new_data <- readxl::read_excel(input_file) %>%
  prepare_data()

post_data <- new_data %>%
  filter(daysafterTP > 0)

cat("\nData loaded.\n")
cat("Rows:", nrow(new_data), "\n")
cat("Post-aHSCT rows:", nrow(post_data), "\n")
cat("Patients:", n_distinct(new_data$Patient), "\n\n")

count_nonmissing_pre_post <- function(df) {
  df %>%
    summarise(
      Before_GCIPL = sum(daysafterTP < 0 & !is.na(GCIPL), na.rm = TRUE),
      Before_RNFLG = sum(daysafterTP < 0 & !is.na(RNFLG), na.rm = TRUE),
      After_GCIPL = sum(daysafterTP > 0 & !is.na(GCIPL), na.rm = TRUE),
      After_RNFLG = sum(daysafterTP > 0 & !is.na(RNFLG), na.rm = TRUE),
      .groups = "drop"
    )
}

pre_post_counts <- bind_rows(
  count_nonmissing_pre_post(new_data) %>% mutate(Group = "Overall", .before = 1),
  new_data %>% group_by(Subtype) %>% count_nonmissing_pre_post() %>%
    ungroup() %>% rename(Group = Subtype)
)

patient_followup <- new_data %>%
  group_by(Patient) %>%
  summarise(
    Subtype = first(Subtype),
    Min_Days = min(daysafterTP, na.rm = TRUE),
    Max_Days = max(daysafterTP, na.rm = TRUE),
    Range_Days = Max_Days - Min_Days,
    .groups = "drop"
  )

followup_summary <- bind_rows(
  patient_followup %>%
    summarise(Group = "Overall", across(c(Min_Days, Max_Days, Range_Days),
                                        list(mean = ~mean(.x, na.rm = TRUE),
                                             sd = ~sd(.x, na.rm = TRUE),
                                             min = ~min(.x, na.rm = TRUE),
                                             max = ~max(.x, na.rm = TRUE)))),
  patient_followup %>%
    group_by(Subtype) %>%
    summarise(Group = as.character(first(Subtype)),
              across(c(Min_Days, Max_Days, Range_Days),
                     list(mean = ~mean(.x, na.rm = TRUE),
                          sd = ~sd(.x, na.rm = TRUE),
                          min = ~min(.x, na.rm = TRUE),
                          max = ~max(.x, na.rm = TRUE))),
              .groups = "drop") %>%
    select(-Subtype)
)

patients_with_pre_timepoints <- new_data %>%
  distinct(Patient, daysafterTP, .keep_all = TRUE) %>%
  filter(daysafterTP < 0) %>%
  group_by(Patient) %>%
  summarise(N_pre_timepoints = n(), .groups = "drop") %>%
  summarise(Patients_with_any_pre_timepoint = sum(N_pre_timepoints >= 1))

patients_with_pre_timepoints_by_subtype <- new_data %>%
  distinct(Patient, daysafterTP, .keep_all = TRUE) %>%
  filter(daysafterTP < 0) %>%
  group_by(Patient, Subtype) %>%
  summarise(N_pre_timepoints = n(), .groups = "drop") %>%
  filter(N_pre_timepoints >= 1) %>%
  group_by(Subtype) %>%
  summarise(Patients_with_any_pre_timepoint = n(), .groups = "drop")


###############################################################################
# 5. Post-aHSCT subtype models
###############################################################################

fit_post_subtype_model <- function(df, outcome) {
  
  df_var <- df %>%
    filter(
      !is.na(.data[[outcome]]),
      !is.na(daysafterTP),
      !is.na(Subtype),
      !is.na(Gender),
      !is.na(Age_at_transplantation)
    )
  
  full_formula <- as.formula(
    paste0(
      outcome,
      " ~ daysafterTP * Subtype + Gender + Age_at_transplantation + (1 | Patient)"
    )
  )
  
  reduced_formula <- as.formula(
    paste0(
      outcome,
      " ~ daysafterTP + Subtype + Gender + Age_at_transplantation + (1 | Patient)"
    )
  )
  
  full_reml <- lmer(
    full_formula,
    data = df_var,
    REML = TRUE,
    na.action = na.exclude
  )
  
  reduced_reml <- lmer(
    reduced_formula,
    data = df_var,
    REML = TRUE,
    na.action = na.exclude
  )
  
  lrt_original <- anova(reduced_reml, full_reml)
  
  list(
    data = df_var,
    full_reml = full_reml,
    reduced_reml = reduced_reml,
    lrt = lrt_original
  )
}

extract_slope_linear_combo <- function(model, subtype) {
  
  fe <- fixef(model)
  V  <- vcov(model)
  
  base_term <- "daysafterTP"
  interaction_term <- paste0("daysafterTP:Subtype", subtype)
  
  if (subtype == "PPMS" || !(interaction_term %in% names(fe))) {
    estimate <- unname(fe[base_term])
    se <- sqrt(V[base_term, base_term])
  } else {
    estimate <- unname(fe[base_term] + fe[interaction_term])
    se <- sqrt(
      V[base_term, base_term] +
        V[interaction_term, interaction_term] +
        2 * V[base_term, interaction_term]
    )
  }
  
  tibble(
    Subtype = subtype,
    Slope_per_day = estimate,
    SE_per_day = se,
    Slope_per_year = estimate * 365.25,
    SE_per_year = se * 365.25,
    CI95_low_per_year = (estimate - 1.96 * se) * 365.25,
    CI95_high_per_year = (estimate + 1.96 * se) * 365.25
  )
}


extract_post_subtype_results <- function(fit_obj, outcome) {
  
  model <- fit_obj$full_reml
  r2 <- MuMIn::r.squaredGLMM(model)
  lrt <- fit_obj$lrt
  
  chi_sq <- unname(lrt$Chisq[2])
  df_lrt <- unname(lrt$Df[2])
  p_val  <- unname(lrt$`Pr(>Chisq)`[2])
  
  slope_wide <- bind_rows(
    lapply(c("RRMS", "SPMS", "PPMS"), function(st) {
      extract_slope_linear_combo(model, st)
    })
  ) %>%
    select(Subtype, Slope_per_year, SE_per_year) %>%
    pivot_wider(
      names_from = Subtype,
      values_from = c(Slope_per_year, SE_per_year),
      names_glue = "{Subtype}_{.value}"
    )
  
  bind_cols(
    tibble(
      Variable = outcome,
      Layer = clean_layer_name(outcome),
      N_rows = nrow(fit_obj$data),
      N_patients = n_distinct(fit_obj$data$Patient),
      Test = "LMM likelihood-ratio test"
      Compared_effect = "daysafterTP:Subtype interaction"
      Chi_square = chi_sq,
      df = df_lrt,
      p_value = p_val,
      AIC_REML = AIC(fit_obj$full_reml),
      BIC_REML = BIC(fit_obj$full_reml),
      R2_marginal_REML = r2[1, "R2m"],
      R2_conditional_REML = r2[1, "R2c"],
      Legend_text = paste0(
        clean_layer_name(outcome),
        ": \u03c7\u00b2(",
        df_lrt,
        ") = ",
        sprintf("%.2f", chi_sq),
        ", ",
        format_p(p_val)
      )
    ),
    slope_wide
  )
}


post_subtype_fits <- setNames(
  lapply(all_layers, function(v) fit_post_subtype_model(post_data, v)),
  all_layers
)

post_subtype_results <- bind_rows(
  lapply(names(post_subtype_fits), function(v) {
    extract_post_subtype_results(post_subtype_fits[[v]], v)
  })
)

post_subtype_table_for_manuscript <- post_subtype_results %>%
  filter(Variable %in% figure_layers) %>%
  transmute(
    Layer,
    RRMS_atrophy_rate_um_per_year = RRMS_Slope_per_year,
    RRMS_SE = RRMS_SE_per_year,
    SPMS_atrophy_rate_um_per_year = SPMS_Slope_per_year,
    SPMS_SE = SPMS_SE_per_year,
    PPMS_atrophy_rate_um_per_year = PPMS_Slope_per_year,
    PPMS_SE = PPMS_SE_per_year,
    Chi_square = Chi_square,
    df = df,
    p_value = p_value
  )

cat("\nPost-aHSCT subtype model results:\n")
print(post_subtype_results, width = Inf)

cat("\nFigure legend statistics for post-subtype trajectory figure:\n")
cat(
  paste(
    post_subtype_results %>%
      filter(Variable %in% figure_layers) %>%
      pull(Legend_text),
    collapse = "; "
  )
)
cat("\n")

###############################################################################
# 6. Post-aHSCT subtype trajectory figure
###############################################################################

make_post_subtype_plot <- function(df_all, df_post, fit_obj, outcome, out_dir) {
  coefs <- fixef(fit_obj$full_reml)

  variable_data <- df_all %>%
    filter(!is.na(.data[[outcome]])) %>%
    group_by(Patient, side) %>%
    filter(n() >= 2) %>%
    ungroup()

  median_age <- median(df_post$Age_at_transplantation, na.rm = TRUE)

  intercept_ppms <- safe_coef(coefs, "(Intercept)") +
    safe_coef(coefs, "Age_at_transplantation") * median_age
  intercept_rrms <- intercept_ppms + safe_coef(coefs, "SubtypeRRMS")
  intercept_spms <- intercept_ppms + safe_coef(coefs, "SubtypeSPMS")

  slope_ppms <- safe_coef(coefs, "daysafterTP")
  slope_rrms <- slope_ppms + safe_coef(coefs, "daysafterTP:SubtypeRRMS")
  slope_spms <- slope_ppms + safe_coef(coefs, "daysafterTP:SubtypeSPMS")

  p_value <- fit_obj$lrt$`Pr(>Chisq)`[2]
  p_label <- ifelse(p_value < 0.001, "p-value: <0.001", paste0("p-value: ", sprintf("%.3f", p_value)))

  line_data <- bind_rows(
    tibble(daysafterTP = c(0, 2000), Thickness = intercept_ppms + slope_ppms * c(0, 2000), Subtype = "PPMS"),
    tibble(daysafterTP = c(0, 2000), Thickness = intercept_rrms + slope_rrms * c(0, 2000), Subtype = "RRMS"),
    tibble(daysafterTP = c(0, 2000), Thickness = intercept_spms + slope_spms * c(0, 2000), Subtype = "SPMS")
  )

  p <- ggplot(variable_data, aes(x = daysafterTP, y = .data[[outcome]], color = Subtype)) +
    geom_line(aes(linetype = ONHistory, group = interaction(Patient, side)), alpha = 0.6, size = 0.3) +
    geom_point(aes(shape = Subtype), size = 1.5, show.legend = FALSE) +
    geom_vline(xintercept = 0, color = "grey30", linetype = "dashed", size = 1.5) +
    geom_line(data = line_data, aes(x = daysafterTP, y = Thickness, color = Subtype), size = 2.5) +
    scale_color_manual(values = subtype_colors, guide = guide_legend(title = NULL)) +
    scale_x_continuous(
      limits = c(-150, 2000),
      breaks = c(-150, 0, 500, 1000, 1500, 2000),
      minor_breaks = c(-150, 0, 500, 1000, 1500, 2000)
    ) +
    scale_linetype_manual(values = c("Yes" = "dashed", "No" = "solid"), name = "ON History") +
    labs(x = "Days Since Transplantation", y = paste(clean_layer_name(outcome), "Thickness (um)")) +
    annotate("text", x = 1800, y = max(variable_data[[outcome]], na.rm = TRUE),
             label = p_label, size = 8, hjust = 1) +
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
      legend.position = c(1, 1.1),
      legend.direction = "horizontal",
      legend.justification = c("right", "top"),
      legend.box = "horizontal",
      legend.background = element_blank()
    ) +
    guides(shape = "none", linetype = "none")

  save_plot_all_formats(
    p,
    paste0("LMM_estimate_", outcome),
    file.path(out_dir, outcome),
    width = 25,
    height = 15,
    units = "cm",
    dpi = 300
  )

  p
}

post_subtype_plots <- setNames(
  lapply(figure_layers, function(v) {
    make_post_subtype_plot(new_data, post_data, post_subtype_fits[[v]], v, post_figure_dir)
  }),
  figure_layers
)

post_combined_plot <- combine_saved_panels(
  file_paths = file.path(post_figure_dir, figure_layers, paste0("LMM_estimate_", figure_layers, ".tiff")),
  labels = c("a)", "b)", "c)", "d)", "e)"),
  output_stem = "combined_plots_frozen",
  out_dir = post_figure_dir,
  width = 50,
  height = 50,
  units = "cm",
  dpi = 600
)


###############################################################################
# 7. Optional confounder screening after aHSCT
###############################################################################

confounder_layers <- c("INL", "GCIPL", "RNFLG", "RNFLT", "RNFLPMB")
confounder_predictors <- c(
  "Subtype", "Gender", "Age_at_transplantation",
  "TimeEMtoTransplantation", "ON_Patient"
)

run_confounder_screen <- function(df, outcome) {
  df_var <- df %>% filter(!is.na(.data[[outcome]]))

  if (!("TimeEMtoTransplantation" %in% names(df_var))) {
    return(tibble(Variable = outcome, Layer = clean_layer_name(outcome), Note = "TimeEMtoTransplantation missing"))
  }

  full_formula <- as.formula(
    paste0(outcome, " ~ daysafterTP + Subtype + Gender + Age_at_transplantation + ",
           "TimeEMtoTransplantation + ON_Patient + (1 | Patient)")
  )

  full_reml <- lmer(full_formula, data = df_var, REML = TRUE, na.action = na.exclude)
  full_ml <- lmer(full_formula, data = df_var, REML = FALSE, na.action = na.exclude)
  coef_summary <- summary(full_reml)$coefficients
  r2 <- MuMIn::r.squaredGLMM(full_reml)

  p_values <- setNames(lapply(confounder_predictors, function(pred) {
    reduced_formula <- update(full_formula, as.formula(paste(". ~ . -", pred)))
    reduced_ml <- lmer(reduced_formula, data = df_var, REML = FALSE, na.action = na.exclude)
    anova(reduced_ml, full_ml)$`Pr(>Chisq)`[2]
  }), confounder_predictors)

  tibble(
    Variable = outcome,
    Layer = clean_layer_name(outcome),
    AIC_ML = AIC(full_ml),
    BIC_ML = BIC(full_ml),
    R2_marginal_REML = r2[1, "R2m"],
    R2_conditional_REML = r2[1, "R2c"],
    Subtype_p = p_values[["Subtype"]],
    Gender_p = p_values[["Gender"]],
    Age_at_transplantation_p = p_values[["Age_at_transplantation"]],
    TimeEMtoTransplantation_p = p_values[["TimeEMtoTransplantation"]],
    ON_Patient_p = p_values[["ON_Patient"]],
    ON_Yes_Estimate = if ("ON_PatientYes" %in% rownames(coef_summary)) coef_summary["ON_PatientYes", "Estimate"] else NA_real_,
    ON_Yes_SE = if ("ON_PatientYes" %in% rownames(coef_summary)) coef_summary["ON_PatientYes", "Std. Error"] else NA_real_
  )
}

confounder_screen_results <- bind_rows(
  lapply(confounder_layers, function(v) run_confounder_screen(post_data, v))
)


###############################################################################
# 8. Stage/timepoint assignment
###############################################################################

assign_unique_stage <- function(df) {
  df_stage <- df %>%
    mutate(
      stage_old = if ("stage" %in% names(.)) as.character(stage) else NA_character_,
      stage = case_when(
        daysafterTP < 0 ~ "Pretreatment",
        daysafterTP <= 225 ~ "M3",
        daysafterTP <= 540 ~ "M12",
        daysafterTP <= 900 ~ "M24",
        TRUE ~ "M36"
      ),
      target = case_when(
        stage == "Pretreatment" ~ 0,
        stage == "M3" ~ 90,
        stage == "M12" ~ 360,
        stage == "M24" ~ 720,
        stage == "M36" ~ 1080
      )
    )

  df_stage %>%
    group_by(Patient, side, stage) %>%
    mutate(
      stage_rank = ifelse(
        stage == "Pretreatment",
        rank(desc(daysafterTP), ties.method = "first"),
        rank(abs(daysafterTP - target), ties.method = "first")
      ),
      stage_unique = ifelse(stage_rank == 1, as.character(stage), NA_character_)
    ) %>%
    ungroup() %>%
    select(-target, -stage_rank)
}

new_data_stage <- assign_unique_stage(new_data)

stage_summary_by_subtype <- new_data_stage %>%
  group_by(Subtype, stage_unique) %>%
  summarise(
    row_count = n(),
    unique_patients = n_distinct(Patient),
    daysafterTP_min = min(daysafterTP, na.rm = TRUE),
    daysafterTP_max = max(daysafterTP, na.rm = TRUE),
    daysafterTP_mean = mean(daysafterTP, na.rm = TRUE),
    daysafterTP_sd = sd(daysafterTP, na.rm = TRUE),
    daysafterTP_median = median(daysafterTP, na.rm = TRUE),
    GCIPL_nonmissing_rows = sum(!is.na(GCIPL)),
    GCIPL_unique_patients = n_distinct(Patient[!is.na(GCIPL)]),
    RNFLG_nonmissing_rows = sum(!is.na(RNFLG)),
    RNFLG_unique_patients = n_distinct(Patient[!is.na(RNFLG)]),
    .groups = "drop"
  )

stage_summary_overall <- new_data_stage %>%
  group_by(stage_unique) %>%
  summarise(
    row_count = n(),
    unique_patients = n_distinct(Patient),
    daysafterTP_min = min(daysafterTP, na.rm = TRUE),
    daysafterTP_max = max(daysafterTP, na.rm = TRUE),
    daysafterTP_mean = mean(daysafterTP, na.rm = TRUE),
    daysafterTP_sd = sd(daysafterTP, na.rm = TRUE),
    daysafterTP_median = median(daysafterTP, na.rm = TRUE),
    GCIPL_nonmissing_rows = sum(!is.na(GCIPL)),
    GCIPL_unique_patients = n_distinct(Patient[!is.na(GCIPL)]),
    RNFLG_nonmissing_rows = sum(!is.na(RNFLG)),
    RNFLG_unique_patients = n_distinct(Patient[!is.na(RNFLG)]),
    .groups = "drop"
  )

stage_model_data <- new_data_stage %>%
  filter(Patient %in% Patient[stage_unique == "Pretreatment"])


###############################################################################
# 9. Stage/timepoint LMMs and boxplot figure
###############################################################################

fit_stage_model <- function(df, outcome) {
  df_var <- df %>%
    filter(!is.na(.data[[outcome]]), !is.na(stage_unique), stage_unique != "M36") %>%
    mutate(stage_unique = factor(stage_unique, levels = stage_order))

  full_formula <- as.formula(paste0(outcome, " ~ stage_unique + (1 | Patient)"))
  reduced_formula <- as.formula(paste0(outcome, " ~ (1 | Patient)"))

  full_ml <- lmer(full_formula, data = df_var, REML = FALSE, na.action = na.exclude)
  reduced_ml <- lmer(reduced_formula, data = df_var, REML = FALSE, na.action = na.exclude)

  list(
    data = df_var,
    full_ml = full_ml,
    reduced_ml = reduced_ml,
    lrt = anova(reduced_ml, full_ml),
    emmeans = emmeans(full_ml, pairwise ~ stage_unique)
  )
}

stage_fits <- setNames(lapply(stage_layers, function(v) fit_stage_model(stage_model_data, v)), stage_layers)

stage_lrt_results <- bind_rows(lapply(stage_layers, function(v) {
  fit <- stage_fits[[v]]
  chi_sq <- fit$lrt$Chisq[2]
  df_lrt <- fit$lrt$Df[2]
  p_val <- fit$lrt$`Pr(>Chisq)`[2]

  tibble(
    Variable = v,
    Layer = clean_layer_name(v),
    N_rows = nrow(fit$data),
    N_patients = n_distinct(fit$data$Patient),
    Test = "LMM likelihood-ratio test",
    Compared_effect = "stage_unique",
    Chi_square = chi_sq,
    df = df_lrt,
    p_value = p_val,
    Legend_text = paste0(clean_layer_name(v), ": \\u03c7\\u00b2(", df_lrt, ") = ",
                         sprintf("%.2f", chi_sq), ", ", format_p(p_val))
  )
}))

stage_emmeans_results <- bind_rows(lapply(stage_layers, function(v) {
  as.data.frame(summary(stage_fits[[v]]$emmeans$contrasts)) %>%
    as_tibble() %>%
    mutate(Variable = v, Layer = clean_layer_name(v), .before = 1)
}))

stage_descriptive_stats <- bind_rows(lapply(stage_layers, function(v) {
  stage_fits[[v]]$data %>%
    group_by(stage_unique) %>%
    summarise(
      Variable = v,
      Layer = clean_layer_name(v),
      Mean = mean(.data[[v]], na.rm = TRUE),
      SD = sd(.data[[v]], na.rm = TRUE),
      Median = median(.data[[v]], na.rm = TRUE),
      IQR = IQR(.data[[v]], na.rm = TRUE),
      Min = min(.data[[v]], na.rm = TRUE),
      Max = max(.data[[v]], na.rm = TRUE),
      N_rows = n(),
      N_patients = n_distinct(Patient),
      daysafterTP_min = min(daysafterTP, na.rm = TRUE),
      daysafterTP_max = max(daysafterTP, na.rm = TRUE),
      daysafterTP_mean = mean(daysafterTP, na.rm = TRUE),
      daysafterTP_sd = sd(daysafterTP, na.rm = TRUE),
      daysafterTP_median = median(daysafterTP, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    select(Variable, Layer, everything())
}))

make_stage_boxplot <- function(fit_obj, outcome, out_dir) {
  df_var <- fit_obj$data %>% mutate(stage_unique = factor(stage_unique, levels = stage_order))
  p_val <- fit_obj$lrt$`Pr(>Chisq)`[2]
  p_label <- ifelse(p_val < 0.001, "p < 0.001", paste0("p = ", sprintf("%.3f", p_val)))
  line_y <- max(df_var[[outcome]], na.rm = TRUE) * 1.015

  p <- ggplot(df_var, aes(x = stage_unique, y = .data[[outcome]])) +
    geom_boxplot(outlier.shape = NA, fill = "lightblue", color = "black", alpha = 0.7, size = 3) +
    geom_jitter(aes(color = Subtype), width = 0.2, alpha = 0.8, size = 8) +
    scale_color_manual(values = subtype_colors, guide = "none") +
    geom_segment(aes(x = 1, xend = 4, y = line_y, yend = line_y), color = "black", size = 2.5) +
    annotate("text", x = 2.5, y = line_y * 1.02, label = p_label, size = 14, color = "black") +
    geom_vline(xintercept = 1.5, linetype = "dashed", color = "gray30", size = 5) +
    labs(x = "Timepoint", y = paste(clean_layer_name(outcome), "Thickness (um)")) +
    theme_minimal(base_size = 40) +
    theme(
      axis.title.x = element_text(face = "bold", size = 40),
      axis.title.y = element_text(face = "bold", size = 40),
      axis.text = element_text(size = 40),
      axis.ticks.x = element_line(size = 1.5, color = "black"),
      axis.ticks.length = unit(0.4, "cm"),
      axis.line.x = element_line(size = 1.5, color = "black"),
      axis.line.y = element_line(size = 1.5, color = "black"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      panel.border = element_blank()
    ) +
    scale_x_discrete(drop = FALSE)

  save_plot_all_formats(p, paste0("Boxplot_", outcome), out_dir, width = 15, height = 15,
                        units = "in", dpi = 600)
  p
}

stage_boxplots <- setNames(
  lapply(stage_layers, function(v) make_stage_boxplot(stage_fits[[v]], v, stage_figure_dir)),
  stage_layers
)

legend_plot <- ggplot(stage_model_data, aes(x = stage_unique, y = GCIPL, color = Subtype)) +
  geom_point() +
  scale_color_manual(values = subtype_colors) +
  theme_minimal(base_size = 34) +
  theme(
    legend.title = element_blank(),
    legend.text = element_text(size = 34),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.position = "right"
  ) +
  guides(color = guide_legend(override.aes = list(size = 6)))

legend_only_plot <- cowplot::ggdraw(cowplot::get_legend(legend_plot))
ggsave(file.path(stage_figure_dir, "panel_f_legend_only.tiff"), legend_only_plot, width = 6, height = 6, dpi = 600)
ggsave(file.path(stage_figure_dir, "panel_f_legend_only.svg"), legend_only_plot, width = 6, height = 6)

stage_file_paths <- c(
  file.path(stage_figure_dir, "Boxplot_RNFLG.tiff"),
  file.path(stage_figure_dir, "Boxplot_RNFLT.tiff"),
  file.path(stage_figure_dir, "Boxplot_RNFLPMB.tiff"),
  file.path(stage_figure_dir, "Boxplot_GCIPL.tiff"),
  file.path(stage_figure_dir, "Boxplot_INL.tiff"),
  file.path(stage_figure_dir, "panel_f_legend_only.tiff")
)

stage_combined_plot <- combine_saved_panels(
  file_paths = stage_file_paths,
  labels = c("a)", "b)", "c)", "d)", "e)", ""),
  output_stem = "combined_plots_frozen",
  out_dir = stage_figure_dir,
  width = 35,
  height = 50,
  units = "cm",
  dpi = 600
)

cat("\nStage/timepoint figure legend statistics:\n")
cat(paste(stage_lrt_results$Legend_text, collapse = "; "))
cat("\n")


###############################################################################
# 10. Stage analyses within each subtype
###############################################################################

run_stage_within_subtype <- function(df, subtype, outcome) {
  df_var <- df %>%
    filter(Subtype == subtype, !is.na(.data[[outcome]]), !is.na(stage_unique), stage_unique != "M36") %>%
    mutate(stage_unique = factor(stage_unique, levels = stage_order))

  if (nrow(df_var) < 3 || n_distinct(df_var$stage_unique) < 2) {
    return(tibble(
      Subtype = subtype,
      Variable = outcome,
      Layer = clean_layer_name(outcome),
      N_rows = nrow(df_var),
      N_patients = n_distinct(df_var$Patient),
      Chi_square = NA_real_,
      df = NA_real_,
      p_value = NA_real_
    ))
  }

  full_ml <- lmer(as.formula(paste0(outcome, " ~ stage_unique + (1 | Patient)")), data = df_var, REML = FALSE)
  reduced_ml <- lmer(as.formula(paste0(outcome, " ~ (1 | Patient)")), data = df_var, REML = FALSE)
  lrt <- anova(reduced_ml, full_ml)

  tibble(
    Subtype = subtype,
    Variable = outcome,
    Layer = clean_layer_name(outcome),
    N_rows = nrow(df_var),
    N_patients = n_distinct(df_var$Patient),
    Chi_square = lrt$Chisq[2],
    df = lrt$Df[2],
    p_value = lrt$`Pr(>Chisq)`[2]
  )
}

stage_within_subtype_results <- bind_rows(lapply(c("PPMS", "RRMS", "SPMS"), function(st) {
  bind_rows(lapply(stage_layers, function(v) run_stage_within_subtype(stage_model_data, st, v)))
}))

stage_descriptive_by_subtype <- bind_rows(lapply(c("PPMS", "RRMS", "SPMS"), function(st) {
  bind_rows(lapply(stage_layers, function(v) {
    stage_model_data %>%
      filter(Subtype == st, !is.na(.data[[v]]), !is.na(stage_unique), stage_unique != "M36") %>%
      group_by(Subtype, stage_unique) %>%
      summarise(
        Variable = v,
        Layer = clean_layer_name(v),
        Mean = mean(.data[[v]], na.rm = TRUE),
        SD = sd(.data[[v]], na.rm = TRUE),
        Median = median(.data[[v]], na.rm = TRUE),
        IQR = IQR(.data[[v]], na.rm = TRUE),
        Min = min(.data[[v]], na.rm = TRUE),
        Max = max(.data[[v]], na.rm = TRUE),
        N_rows = n(),
        N_patients = n_distinct(Patient),
        daysafterTP_min = min(daysafterTP, na.rm = TRUE),
        daysafterTP_max = max(daysafterTP, na.rm = TRUE),
        daysafterTP_mean = mean(daysafterTP, na.rm = TRUE),
        daysafterTP_sd = sd(daysafterTP, na.rm = TRUE),
        daysafterTP_median = median(daysafterTP, na.rm = TRUE),
        .groups = "drop"
      )
  }))
}))


###############################################################################
# 11. Optional post-hoc subtype slope contrasts
###############################################################################
posthoc_slope_contrasts <- bind_rows(lapply(all_layers, function(v) {
  as.data.frame(
    emmeans::emtrends(
      post_subtype_fits[[v]]$full_reml,
      pairwise ~ Subtype,
      var = "daysafterTP"
    )$contrasts
  ) %>%
    as_tibble() %>%
    mutate(
      Variable = v,
      Layer = clean_layer_name(v),
      estimate_per_year = estimate * 365.25,
      SE_per_year = SE * 365.25,
      CI95_low_per_year = estimate_per_year - 1.96 * SE_per_year,
      CI95_high_per_year = estimate_per_year + 1.96 * SE_per_year,
      .before = 1
    )
}))

###############################################################################
# 12. Export tables
###############################################################################

wb <- createWorkbook()

addWorksheet(wb, "pre_post_counts")
writeData(wb, "pre_post_counts", pre_post_counts)

addWorksheet(wb, "followup_summary")
writeData(wb, "followup_summary", followup_summary)

addWorksheet(wb, "patients_pre_timepoints")
writeData(wb, "patients_pre_timepoints", patients_with_pre_timepoints)

addWorksheet(wb, "patients_pre_by_subtype")
writeData(wb, "patients_pre_by_subtype", patients_with_pre_timepoints_by_subtype)

addWorksheet(wb, "post_subtype_results")
writeData(wb, "post_subtype_results", post_subtype_results)

addWorksheet(wb, "post_subtype_table")
writeData(wb, "post_subtype_table", post_subtype_table_for_manuscript)

addWorksheet(wb, "confounder_screen")
writeData(wb, "confounder_screen", confounder_screen_results)

addWorksheet(wb, "stage_summary_overall")
writeData(wb, "stage_summary_overall", stage_summary_overall)

addWorksheet(wb, "stage_summary_subtype")
writeData(wb, "stage_summary_subtype", stage_summary_by_subtype)

addWorksheet(wb, "stage_lrt_results")
writeData(wb, "stage_lrt_results", stage_lrt_results)

addWorksheet(wb, "stage_emmeans")
writeData(wb, "stage_emmeans", stage_emmeans_results)

addWorksheet(wb, "stage_descriptive")
writeData(wb, "stage_descriptive", stage_descriptive_stats)

addWorksheet(wb, "stage_within_subtype")
writeData(wb, "stage_within_subtype", stage_within_subtype_results)

addWorksheet(wb, "stage_desc_by_subtype")
writeData(wb, "stage_desc_by_subtype", stage_descriptive_by_subtype)

addWorksheet(wb, "posthoc_slope_contrasts")
writeData(wb, "posthoc_slope_contrasts", posthoc_slope_contrasts)

saveWorkbook(
  wb,
  file.path(table_dir, "post_subtypes_outputs.xlsx"),
  overwrite = TRUE
)

cat("\nAnalysis complete.\n")
cat("Tables saved to: ", file.path(table_dir, "post_subtypes_outputs.xlsx"), "\n", sep = "")
cat("Post-subtype trajectory figures saved to: ", post_figure_dir, "\n", sep = "")
cat("Stage boxplot figures saved to: ", stage_figure_dir, "\n", sep = "")


###############################################################################
# Appendix: figure-level test statistics for legends
###############################################################################


###############################################################################
# A. Post-aHSCT trajectory figure statistics
###############################################################################

# Figure: post-aHSCT subtype trajectories
# Model used in the main script:
#   layer ~ daysafterTP * Subtype + Gender + Age_at_transplantation + (1 | Patient)
#
# Test reported:
#   Original REML model comparison:
#   full model versus update(full_model, . ~ . - Subtype)
#
# This reproduces the test used for the p-values shown in the trajectory panels.

post_trajectory_figure_stats <- post_subtype_results %>%
  filter(Variable %in% figure_layers) %>%
  mutate(
    Layer = factor(Layer, levels = clean_layer_name(figure_layers)),
    Legend_text = paste0(
      Layer,
      ": \u03c7\u00b2(",
      df,
      ") = ",
      sprintf("%.2f", Chi_square),
      ", ",
      format_p(p_value)
    )
  ) %>%
  arrange(Layer) %>%
  select(
    Variable,
    Layer,
    N_rows,
    N_patients,
    Test,
    Compared_effect,
    Chi_square,
    df,
    p_value,
    Legend_text
  )

cat("\nPost-aHSCT trajectory figure statistics:\n")
print(post_trajectory_figure_stats, width = Inf)

cat("\nCopy-paste for post-aHSCT trajectory figure legend:\n")
cat(paste(post_trajectory_figure_stats$Legend_text, collapse = "; "))
cat("\n")


###############################################################################
# B. Stage/timepoint boxplot figure statistics
###############################################################################

stage_boxplot_figure_stats <- stage_lrt_results %>%
  filter(Variable %in% stage_layers) %>%
  mutate(
    Layer = factor(Layer, levels = clean_layer_name(stage_layers)),
    Legend_text = paste0(
      Layer,
      ": \u03c7\u00b2(",
      df,
      ") = ",
      sprintf("%.2f", Chi_square),
      ", ",
      format_p(p_value)
    )
  ) %>%
  arrange(Layer) %>%
  select(
    Variable,
    Layer,
    N_rows,
    N_patients,
    Test,
    Compared_effect,
    Chi_square,
    df,
    p_value,
    Legend_text
  )

cat("\nStage/timepoint boxplot figure statistics:\n")
print(stage_boxplot_figure_stats, width = Inf)

cat("\nCopy-paste for stage/timepoint boxplot figure legend:\n")
cat(paste(stage_boxplot_figure_stats$Legend_text, collapse = "; "))
cat("\n")


###############################################################################
# C. Optional export of appendix statistics
###############################################################################

appendix_stats_file <- file.path(
  table_dir,
  "appendix_figure_test_statistics.xlsx"
)

wb_stats <- createWorkbook()

addWorksheet(wb_stats, "post_trajectory_stats")
writeData(wb_stats, "post_trajectory_stats", post_trajectory_figure_stats)

addWorksheet(wb_stats, "stage_boxplot_stats")
writeData(wb_stats, "stage_boxplot_stats", stage_boxplot_figure_stats)

saveWorkbook(
  wb_stats,
  appendix_stats_file,
  overwrite = TRUE
)

cat("\nAppendix figure test statistics saved to:\n")
cat(appendix_stats_file, "\n")
