# Run all manuscript analysis modules.
    # Execute this file from the repository root.

    root_dir <- normalizePath(getwd(), mustWork = TRUE)
    message("Repository root: ", root_dir)

    modules <- c(
      "scripts/01_primary_ahsct_vs_control/analysis.R",
      "scripts/02_rrms_prepost/analysis.R",
      "scripts/03_post_ahsct_subtypes/analysis.R",
      "scripts/04_baseline_subtype_comparisons/analysis.R",
      "scripts/05_edss_ordinal_outcomes/analysis.R",
      "scripts/06_neda3/analysis.R",
      "scripts/07_hetoms_cohort_counts/analysis.R",
      "scripts/08_baseline_ahsct_vs_control/analysis.R"
    )

    run_module <- function(path) {
      message("
--- Running ", path, " ---")
      source(path, local = new.env(parent = globalenv()))
      message("--- Finished ", path, " ---")
    }

    invisible(lapply(modules, run_module))
    message("
All selected analyses finished. Outputs are written to the results/ folder.")
