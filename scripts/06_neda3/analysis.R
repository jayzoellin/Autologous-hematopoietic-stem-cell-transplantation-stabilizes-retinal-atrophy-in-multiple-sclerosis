###############################################################################
# Analysis module: 06 neda3
###############################################################################

###############################################################################
# NEDA-3 analysis after aHSCT
# Minimal reproducible script for manuscript
###############################################################################

library(readxl)
library(dplyr)
library(tidyr)
library(survival)
library(survminer)
library(purrr)
###############################################################################
# 1. Load data
###############################################################################

output_dir <- file.path("results", "neda3")
table_dir <- file.path(output_dir, "tables")
figure_dir <- file.path(output_dir, "figures")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

df_neda <- read_excel(file.path("data", "data8.xlsx"))

###############################################################################
# 2. Create one survival row per patient
# Event = first loss of NEDA-3, i.e. first "nein"
###############################################################################

df_neda_surv <- df_neda %>%
  group_by(studid) %>%
  arrange(stage_numeric, .by_group = TRUE) %>%
  summarise(
    had_event = any(NEDA_3 == "nein"),
    stage_numeric = ifelse(
      had_event,
      min(stage_numeric[NEDA_3 == "nein"]),
      max(stage_numeric)
    ),
    event = ifelse(had_event, 1, 0),
    demog_mstype = first(demog_mstype),
    .groups = "drop"
  )

cat("\nSurvival dataset by subtype:\n")
print(table(df_neda_surv$demog_mstype))

cat("\nEvent table: 1 = NEDA-3 loss, 0 = maintained/censored\n")
print(table(df_neda_surv$demog_mstype, df_neda_surv$event))

###############################################################################
# 3. Kaplan-Meier analysis
###############################################################################

fit_neda <- survfit(
  Surv(stage_numeric, event) ~ demog_mstype,
  data = df_neda_surv
)

cat("\nKaplan-Meier summary at 6, 12, 24, and 36 months:\n")
print(summary(fit_neda, times = c(6, 12, 24, 36), extend = TRUE))

summary_km <- summary(fit_neda)

km_table <- data.frame(
  Strata = summary_km$strata,
  Time = summary_km$time,
  At_Risk = summary_km$n.risk,
  Events = summary_km$n.event,
  Censored = summary_km$n.censor,
  Survival_Probability = summary_km$surv,
  Lower_CI = summary_km$lower,
  Upper_CI = summary_km$upper
)

cat("\nKaplan-Meier table:\n")
print(km_table)

###############################################################################
# 4. Log-rank tests
###############################################################################

logrank_test <- survdiff(
  Surv(stage_numeric, event) ~ demog_mstype,
  data = df_neda_surv
)

logrank_p <- pchisq(
  logrank_test$chisq,
  df = length(logrank_test$n) - 1,
  lower.tail = FALSE
)

cat("\nGlobal log-rank test:\n")
print(logrank_test)
cat("\nGlobal log-rank p-value:\n")
print(logrank_p)

pairwise_logrank <- pairwise_survdiff(
  Surv(stage_numeric, event) ~ demog_mstype,
  data = df_neda_surv,
  p.adjust.method = "BH"
)

cat("\nPairwise log-rank tests with BH adjustment:\n")
print(pairwise_logrank)

###############################################################################
# 5. NEDA-3 maintained at last follow-up
###############################################################################

neda_last_fu <- df_neda_surv %>%
  mutate(
    NEDA3_status_lastFU = ifelse(event == 0, "Maintained", "Lost")
  )

neda_last_fu_overall <- neda_last_fu %>%
  summarise(
    Group = "Overall",
    N = n_distinct(studid),
    n_maintained = sum(event == 0),
    percent_maintained = 100 * n_maintained / N
  )

neda_last_fu_by_subtype <- neda_last_fu %>%
  group_by(demog_mstype) %>%
  summarise(
    Group = first(demog_mstype),
    N = n_distinct(studid),
    n_maintained = sum(event == 0),
    percent_maintained = 100 * n_maintained / N,
    .groups = "drop"
  ) %>%
  select(Group, N, n_maintained, percent_maintained)

neda_last_fu_table <- bind_rows(
  neda_last_fu_overall,
  neda_last_fu_by_subtype
) %>%
  mutate(
    result = paste0(
      n_maintained, "/", N,
      " (", round(percent_maintained, 1), "%)"
    )
  )

cat("\nNEDA-3 maintained at last follow-up:\n")
print(neda_last_fu_table)

###############################################################################
# 6. Fisher tests for NEDA-3 maintained vs lost at last follow-up
###############################################################################

tab_global <- table(
  neda_last_fu$demog_mstype,
  neda_last_fu$NEDA3_status_lastFU
)

cat("\nContingency table: subtype × NEDA-3 status at last follow-up\n")
print(tab_global)

global_fisher <- fisher.test(tab_global)

cat("\nGlobal Fisher test:\n")
print(global_fisher)

groups <- c("RRMS", "SPMS", "PPMS")

pairwise_fisher_results <- combn(groups, 2, simplify = FALSE) %>%
  map_dfr(function(g) {
    tmp <- neda_last_fu %>%
      filter(demog_mstype %in% g)
    
    tab <- table(tmp$demog_mstype, tmp$NEDA3_status_lastFU)
    test <- fisher.test(tab)
    
    data.frame(
      comparison = paste(g, collapse = " vs "),
      p_value = test$p.value
    )
  }) %>%
  mutate(
    p_adjusted_BH = p.adjust(p_value, method = "BH")
  )

cat("\nPairwise Fisher tests with BH adjustment:\n")
print(pairwise_fisher_results)

###############################################################################
# 9. Kaplan-Meier plot, printed only
###############################################################################


# Dynamically assign nice legend labels
strata_map <- setNames(
  c("PPMS", "RRMS", "SPMS"),
  levels(fit_neda$strata))

# Dynamically assign colors based on fit_neda strata
my_colors_fit <- setNames(
  c("#7570b3", "#1b9e69", "#d95f02"),
  levels(fit_neda$strata)
)


# Dynamically assign line types based on fit_neda strata
my_linetypes <- setNames(
  c("solid", "solid", "dotted"),
  levels(fit_neda$strata)
)

# Dynamically assign nice legend labels
strata_map <- setNames(
  c("PPMS", "RRMS", "SPMS"),
  levels(fit_neda$strata)
)


p <- ggsurvplot(
  fit_neda,
  data = df_neda_surv,
  palette = my_colors_fit,
  linetype = my_linetypes,  # Apply custom line types
  censor.shape = "X",  # Add censor markers
  censor.size = 4, 
  xlab = "Months after Transplantation",
  ylab = "Proportion Retaining NEDA3",
  title = "Kaplan-Meier Curve by MS Subtype",
  legend.title = "MS Subtype",
  legend.labs = strata_map,
  risk.table = FALSE,
  pval = TRUE,
  ggtheme = theme_minimal()
)


# Customize the plot
p$plot <- p$plot +
  scale_x_continuous(breaks = c(0, 1, 6, 12, 24, 36)) +  # Custom x-axis breaks
  labs(
    x = "Months after Transplantation",
    y = "Proportion Retaining NEDA3",
    title = ""
  ) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),  # Centered title
    axis.title.x = element_text(size = 16, face = "bold"),  # Customize x-axis label size
    axis.title.y = element_text(size = 16, face = "bold"),  # Customize y-axis label size
    axis.text.x = element_text(size = 16),   # Customize x-axis tick text size
    axis.text.y = element_text(size = 16),   # Customize y-axis tick text size
    legend.title = element_text(size = 16),  # Customize legend title size
    legend.text = element_text(size = 16),   # Customize legend text size
    panel.grid.major = element_blank(),      # No major grid lines
    panel.grid.minor = element_blank(),      # No minor grid lines
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    axis.line = element_line(color = "black", size = 0.5),  # Add axis lines
    axis.ticks = element_line(color = "black", size = 0.4)  # Retain ticks
  )
# Print the corrected plot
print(p)


# appendix

logrank_test <- survival::survdiff(
  survival::Surv(stage_numeric, event) ~ demog_mstype,
  data = df_neda_surv
)

logrank_chisq <- unname(logrank_test$chisq)
logrank_df <- length(logrank_test$n) - 1
logrank_p <- stats::pchisq(
  logrank_chisq,
  df = logrank_df,
  lower.tail = FALSE
)

logrank_legend_stats <- tibble::tibble(
  Test = "Global log-rank test",
  Outcome = "Time to loss of NEDA-3",
  Grouping_variable = "MS subtype",
  Chi_square = logrank_chisq,
  df = logrank_df,
  p_value = logrank_p,
  Legend_text = paste0(
    "Global log-rank test: \u03c7\u00b2(",
    logrank_df,
    ") = ",
    sprintf("%.2f", logrank_chisq),
    ", ",
    ifelse(
      logrank_p < 0.001,
      "p < 0.001",
      paste0("p = ", sprintf("%.3f", logrank_p))
    )
  )
)

cat("\nFigure legend statistics for NEDA-3 Kaplan-Meier plot:\n")
print(logrank_legend_stats, width = Inf)

cat("\nCopy-paste for figure legend:\n")
cat(logrank_legend_stats$Legend_text)
cat("\n")

