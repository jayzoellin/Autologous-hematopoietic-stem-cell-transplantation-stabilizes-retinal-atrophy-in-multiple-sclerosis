###############################################################################
# Analysis module: 07 hetoms cohort counts
###############################################################################

library(readxl)
library(dplyr)
library(tidyr)

# ===== path =====
file_hetoms <- file.path("data", "data9.xlsx")

na_values <- c("", "NA", "N/A", "n/a", "#N/A")

excel_date <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, "POSIXct") | inherits(x, "POSIXt")) return(as.Date(x))
  as.Date(as.numeric(x), origin = "1899-12-30")
}

# ===== load data =====
dat <- read_excel(file_hetoms, na = na_values)

dat <- dat %>%
  mutate(
    DOOCT = excel_date(DOOCT),
    DOON_6M = excel_date(DOON_6M),
    
    Image_Quality = trimws(tolower(as.character(Image_Quality))),
    Image_Quality = na_if(Image_Quality, ""),
    Image_Quality = na_if(Image_Quality, "na"),
    Image_Quality = na_if(Image_Quality, "n/a"),
    
    Pathology = trimws(as.character(Pathology)),
    Pathology = na_if(Pathology, ""),
    Pathology = na_if(Pathology, "NA"),
    Pathology = na_if(Pathology, "N/A"),
    
    Cause = trimws(as.character(Cause)),
    Cause = na_if(Cause, ""),
    Cause = na_if(Cause, "NA"),
    Cause = na_if(Cause, "N/A"),
    
    HETOMS_no_chr = as.character(HETOMS_no)
  )

# ===== ON marking =====
dat <- dat %>%
  group_by(HETOMS_no) %>%
  mutate(
    first_OCT = min(DOOCT, na.rm = TRUE),
    has_DOON_6M = any(!is.na(DOON_6M)),
    last_ON6M = if_else(
      has_DOON_6M,
      max(DOON_6M, na.rm = TRUE),
      as.Date(NA)
    ),
    ONduring = if_else(!is.na(last_ON6M) & last_ON6M > first_OCT, "yes", "no")
  ) %>%
  ungroup() %>%
  mutate(
    remove_on = case_when(
      Eye == "right" & ONduring == "yes" & ON_pat == "right" ~ "yes",
      Eye == "left"  & ONduring == "yes" & ON_pat == "left"  ~ "yes",
      TRUE ~ "no"
    )
  )

# ===== helper functions =====
count_stage <- function(df, label) {
  tibble(
    Step = label,
    Rows = nrow(df),
    Patients = n_distinct(df$HETOMS_no),
    Eyes = n_distinct(df$HETOMS_no, df$Eye),
    Right_eyes = df %>% filter(Eye == "right") %>% summarise(n = n_distinct(HETOMS_no, Eye)) %>% pull(n),
    Left_eyes  = df %>% filter(Eye == "left")  %>% summarise(n = n_distinct(HETOMS_no, Eye)) %>% pull(n),
    pRNFL_G_non_NA = sum(!is.na(df$pRNFL_G)),
    GCIPL_non_NA = sum(!is.na(df$GCIPL)),
    INL_non_NA = sum(!is.na(df$INL)),
    pRNFL_T_non_NA = sum(!is.na(df$pRNFL_T)),
    pRNFL_PMB_non_NA = sum(!is.na(df$pRNFL_PMB))
  )
}

exclusion_stage <- function(excluded_df, remaining_df, label) {
  tibble(
    Exclusion = label,
    Rows_excluded = nrow(excluded_df),
    Patients_affected = n_distinct(excluded_df$HETOMS_no),
    Eyes_affected = n_distinct(excluded_df$HETOMS_no, excluded_df$Eye),
    Complete_patients_removed = n_distinct(
      setdiff(unique(excluded_df$HETOMS_no), unique(remaining_df$HETOMS_no))
    ),
    Complete_eyes_removed = n_distinct(
      anti_join(
        excluded_df %>% distinct(HETOMS_no, Eye),
        remaining_df %>% distinct(HETOMS_no, Eye),
        by = c("HETOMS_no", "Eye")
      )$HETOMS_no,
      anti_join(
        excluded_df %>% distinct(HETOMS_no, Eye),
        remaining_df %>% distinct(HETOMS_no, Eye),
        by = c("HETOMS_no", "Eye")
      )$Eye
    )
  )
}

# ===== sequential exclusions =====

stage_0_raw <- dat

excluded_empty_oct <- stage_0_raw %>%
  filter(rowSums(is.na(across(c(pRNFL_G, GCIPL)))) == 2)

stage_1_oct <- stage_0_raw %>%
  filter(rowSums(is.na(across(c(pRNFL_G, GCIPL)))) < 2)

excluded_non_rrms <- stage_1_oct %>%
  filter(DG != "RRMS" | is.na(DG))

stage_2_rrms <- stage_1_oct %>%
  filter(DG == "RRMS")

mild_ids <- c("censored")

stage_2_rrms <- stage_2_rrms %>%
  mutate(removepatient = if_else(HETOMS_no_chr %in% mild_ids, "yes", "no"))

excluded_mild <- stage_2_rrms %>%
  filter(removepatient == "yes")

stage_3_no_mild <- stage_2_rrms %>%
  filter(removepatient != "yes")

excluded_pathology <- stage_3_no_mild %>%
  filter(!is.na(Pathology))

stage_4_no_pathology <- stage_3_no_mild %>%
  filter(is.na(Pathology))

excluded_quality <- stage_4_no_pathology %>%
  filter(Image_Quality == "bad")

stage_5_quality_ok <- stage_4_no_pathology %>%
  filter(is.na(Image_Quality) | Image_Quality != "bad")


excluded_on <- stage_5_quality_ok %>%
  filter(remove_on == "yes")

final_hetoms <- stage_5_quality_ok %>%
  filter(remove_on != "yes")

# ===== summaries =====
join_check <- stage_0_raw %>%
  summarise(
    Rows = n(),
    Image_Quality_non_NA = sum(!is.na(Image_Quality)),
    Pathology_non_NA = sum(!is.na(Pathology)),
    Cause_non_NA = sum(!is.na(Cause)),
    Bad_quality_rows = sum(Image_Quality == "bad", na.rm = TRUE)
  )

stage_counts <- bind_rows(
  count_stage(stage_0_raw, "0 Raw dataframe"),
  count_stage(excluded_empty_oct, "Excluded empty OCT rows"),
  count_stage(stage_1_oct, "1 After removing empty OCT rows"),
  count_stage(excluded_non_rrms, "Excluded non-RRMS"),
  count_stage(stage_2_rrms, "2 RRMS only"),
  count_stage(excluded_mild, "Excluded mild disease course"),
  count_stage(stage_3_no_mild, "3 After mild-course exclusion"),
  count_stage(excluded_pathology, "Excluded pathology"),
  count_stage(stage_4_no_pathology, "4 After pathology exclusion"),
  count_stage(excluded_quality, "Excluded bad image quality"),
  count_stage(stage_5_quality_ok, "5 After image-quality exclusion"),
  count_stage(excluded_on, "Excluded ON eyes"),
  count_stage(final_hetoms, "6 Final HETOMS cohort")
)

exclusion_summary <- bind_rows(
  exclusion_stage(excluded_empty_oct, stage_1_oct, "Empty OCT rows"),
  exclusion_stage(excluded_non_rrms, stage_2_rrms, "Non-RRMS"),
  exclusion_stage(excluded_mild, stage_3_no_mild, "Mild disease course"),
  exclusion_stage(excluded_quality, stage_5_quality_ok, "Bad image quality"),
  exclusion_stage(excluded_pathology, stage_4_no_pathology, "Pathology"),
  exclusion_stage(excluded_on, final_hetoms, "ON eyes")
)

pathology_causes <- excluded_pathology %>%
  group_by(Pathology, Cause) %>%
  summarise(
    Rows = n(),
    Eyes = n_distinct(HETOMS_no, Eye),
    Patients = n_distinct(HETOMS_no),
    .groups = "drop"
  )

final_by_eye <- final_hetoms %>%
  group_by(Eye) %>%
  summarise(
    Rows = n(),
    Patients = n_distinct(HETOMS_no),
    Eyes = n_distinct(HETOMS_no, Eye),
    pRNFL_G_non_NA = sum(!is.na(pRNFL_G)),
    GCIPL_non_NA = sum(!is.na(GCIPL)),
    INL_non_NA = sum(!is.na(INL)),
    pRNFL_T_non_NA = sum(!is.na(pRNFL_T)),
    pRNFL_PMB_non_NA = sum(!is.na(pRNFL_PMB)),
    .groups = "drop"
  )

final_na_check <- final_hetoms %>%
  summarise(
    Rows = n(),
    Rows_with_both_pRNFL_G_and_GCIPL_NA = sum(is.na(pRNFL_G) & is.na(GCIPL)),
    Rows_with_pRNFL_G_NA = sum(is.na(pRNFL_G)),
    Rows_with_GCIPL_NA = sum(is.na(GCIPL))
  )

# ===== print =====
print(join_check)
print(stage_counts)
print(exclusion_summary)
print(pathology_causes)
print(final_by_eye)
print(final_na_check)