required_packages <- c(
  "readxl", "dplyr", "tidyr", "tibble", "purrr", "stringr", "forcats",
  "ggplot2", "cowplot", "magick", "scales", "lme4", "lmerTest",
  "MuMIn", "ordinal", "emmeans", "ggeffects", "survival", "survminer",
  "car", "rstatix", "openxlsx", "writexl", "svglite"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]

if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}
