###############################################################################
# Analysis module: 08 baseline ahsct vs control
###############################################################################

###############################################################################
# Baseline descriptive statistics: aHSCT vs HETOMS/control
###############################################################################

library(readxl)
library(dplyr)
library(tidyr)
library(car)

data <- read_excel(file.path("data", "data10.xlsx"))

# Ensure correct formats
df_combined <- data %>%
  mutate(
    aHSCT = factor(aHSCT, levels = c("no", "yes")),
    Sex = factor(Sex),
    DOO = as.Date(DOO),
    DOB = as.Date(DOB),
    DOOCT = as.Date(DOOCT),
    DOT = as.Date(DOT)
  )

###############################################################################
# 1. Define baseline OCT visit: first OCT per patient and eye
###############################################################################

baseline_data <- df_combined %>%
  group_by(ID, Eye) %>%
  filter(DOOCT == min(DOOCT, na.rm = TRUE)) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(
    Age_Onset = as.numeric(difftime(DOO, DOB, units = "days")) / 365.25,
    Age_First_OCT = as.numeric(difftime(DOOCT, DOB, units = "days")) / 365.25,
    YSO_First_OCT = YSO
  )

###############################################################################
# 2. Patient-level baseline dataset
###############################################################################

follow_up <- df_combined %>%
  group_by(ID, Eye) %>%
  summarise(
    Follow_Up = if_else(
      first(aHSCT) == "yes" & !is.na(first(DOT)),
      as.numeric(difftime(max(DOOCT, na.rm = TRUE), first(DOT), units = "days")),
      as.numeric(difftime(max(DOOCT, na.rm = TRUE), min(DOOCT, na.rm = TRUE), units = "days"))
    ),
    .groups = "drop"
  )

baseline_data <- baseline_data %>%
  left_join(follow_up, by = c("ID", "Eye"))

baseline_stats <- baseline_data %>%
  group_by(ID, aHSCT) %>%
  summarise(
    Age_Onset = first(Age_Onset),
    Age_First_OCT = first(Age_First_OCT),
    YSO_First_OCT = first(YSO_First_OCT),
    Sex = first(Sex),
    EDSSmax = first(EDSSmax),
    Follow_Up = mean(Follow_Up, na.rm = TRUE),
    .groups = "drop"
  )

###############################################################################
# 3. Helper functions
###############################################################################

summary_mean_sd <- function(df, var) {
  df %>%
    group_by(aHSCT) %>%
    summarise(
      Variable = var,
      N = sum(!is.na(.data[[var]])),
      Mean = mean(.data[[var]], na.rm = TRUE),
      SD = sd(.data[[var]], na.rm = TRUE),
      Min = min(.data[[var]], na.rm = TRUE),
      Max = max(.data[[var]], na.rm = TRUE),
      .groups = "drop"
    )
}

summary_median_iqr_empirical <- function(df, var) {
  df %>%
    group_by(aHSCT) %>%
    summarise(
      Variable = var,
      N = sum(!is.na(.data[[var]])),
      Median = median(.data[[var]], na.rm = TRUE),
      Q1 = quantile(.data[[var]], 0.25, na.rm = TRUE, type = 1),
      Q3 = quantile(.data[[var]], 0.75, na.rm = TRUE, type = 1),
      Min = min(.data[[var]], na.rm = TRUE),
      Max = max(.data[[var]], na.rm = TRUE),
      .groups = "drop"
    )
}

choose_test <- function(df, var) {
  tmp <- df %>%
    select(aHSCT, value = all_of(var)) %>%
    filter(!is.na(value), !is.na(aHSCT))
  
  normal_p <- shapiro.test(tmp$value)$p.value
  
  if (normal_p > 0.05) {
    levene_p <- leveneTest(value ~ aHSCT, data = tmp)$`Pr(>F)`[1]
    
    if (levene_p > 0.05) {
      test <- t.test(value ~ aHSCT, data = tmp, var.equal = TRUE)
      test_name <- "t-test"
    } else {
      test <- t.test(value ~ aHSCT, data = tmp, var.equal = FALSE)
      test_name <- "Welch t-test"
    }
  } else {
    test <- wilcox.test(value ~ aHSCT, data = tmp, exact = FALSE)
    test_name <- "Wilcoxon rank-sum test"
  }
  
  tibble(
    Variable = var,
    Test = test_name,
    P_value = test$p.value
  )
}

wilcox_edss <- function(df, var) {
  tmp <- df %>%
    select(aHSCT, value = all_of(var)) %>%
    filter(!is.na(value), !is.na(aHSCT))
  
  test <- wilcox.test(value ~ aHSCT, data = tmp, exact = FALSE)
  
  tibble(
    Variable = var,
    Test = "Wilcoxon rank-sum test",
    P_value = test$p.value
  )
}

###############################################################################
# 4. Cohort counts
###############################################################################

cohort_counts <- df_combined %>%
  group_by(aHSCT) %>%
  summarise(
    Patients = n_distinct(ID),
    Eyes = n_distinct(ID, Eye),
    Rows = n(),
    Left_eyes = n_distinct(ID[Eye == "left"], Eye[Eye == "left"]),
    Right_eyes = n_distinct(ID[Eye == "right"], Eye[Eye == "right"]),
    Macular_scans_GCIPL = sum(!is.na(GCIPL)),
    Ring_scans_pRNFL_G = sum(!is.na(pRNFL_G)),
    .groups = "drop"
  )

###############################################################################
# 5. Patient-level descriptive statistics
###############################################################################

patient_vars_mean_sd <- c(
  "Age_Onset",
  "Age_First_OCT",
  "YSO_First_OCT",
  "Follow_Up"
)

patient_summary <- bind_rows(
  lapply(patient_vars_mean_sd, function(v) summary_mean_sd(baseline_stats, v))
)

edss_summary <- summary_median_iqr_empirical(baseline_stats, "EDSSmax")

patient_tests <- bind_rows(
  lapply(patient_vars_mean_sd, function(v) choose_test(baseline_stats, v)),
  wilcox_edss(baseline_stats, "EDSSmax")
)

###############################################################################
# 6. Sex distribution and test
###############################################################################

sex_counts <- baseline_stats %>%
  group_by(aHSCT, Sex) %>%
  summarise(
    N = n(),
    .groups = "drop"
  ) %>%
  group_by(aHSCT) %>%
  mutate(Percent = 100 * N / sum(N)) %>%
  ungroup()

sex_table <- table(baseline_stats$Sex, baseline_stats$aHSCT)
sex_test <- chisq.test(sex_table)

###############################################################################
# 7. Baseline retinal layer descriptive statistics
###############################################################################

retinal_vars <- c(
  "pRNFL_G",
  "pRNFL_T",
  "pRNFL_PMB",
  "GCIPL",
  "INL"
)

retinal_summary <- bind_rows(
  lapply(retinal_vars, function(v) summary_mean_sd(baseline_data, v))
)

retinal_tests <- bind_rows(
  lapply(retinal_vars, function(v) choose_test(baseline_data, v))
)

###############################################################################
# 8. Print results
###############################################################################

print(cohort_counts)

print(patient_summary)
print(edss_summary)
print(patient_tests)

print(sex_counts)
print(sex_table)
print(sex_test)

print(retinal_summary)
print(retinal_tests)


###############################################################################
# 9. ON descriptive stats
###############################################################################

on_counts <- matrix(
  c(31, 48 - 31,
    9,  23 - 9),
  nrow = 2,
  byrow = TRUE
)

rownames(on_counts) <- c("Control", "aHSCT")
colnames(on_counts) <- c("ON_history_yes", "ON_history_no")

print(on_counts)

chi_on <- chisq.test(on_counts)
print(chi_on)


if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(
    list(
      cohort_counts = cohort_counts,
      patient_summary = patient_summary,
      edss_summary = edss_summary,
      patient_tests = patient_tests,
      sex_counts = sex_counts,
      sex_table = as.data.frame.matrix(sex_table),
      retinal_summary = retinal_summary,
      retinal_tests = retinal_tests
    ),
    file = file.path(table_dir, "baseline_ahsct_vs_control_outputs.xlsx"),
    overwrite = TRUE
  )
}
