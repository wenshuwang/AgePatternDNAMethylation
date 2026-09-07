# Run aaCpG filtering from the validated preprocessing matrices.
# Thresholds are read from filter_settings.R. Existing filtering outputs under
# relevant_rds/ are replaced because they represent the active threshold run.

if (!file.exists("R/project_paths.R")) {
  stop(
    "Run this file from the AgePatternDNAMethylation project folder.\n",
    "Example:\n",
    "setwd('C:/Users/you/Downloads/AgePatternDNAMethylation-main')\n",
    "source('run_filtering.R')",
    call. = FALSE
  )
}

source("R/project_paths.R")
set_project_root()
source("R/analysis_inputs.R")
source("filter_settings.R")

required <- c(
  "filter_settings.R",
  "analysis/02_filtering_helpers.Rmd",
  "intermediates/POST_sites_18of23_datasets.rds",
  "intermediates/POST_sites_4176_samples.rds",
  "data/matrix/allTRUE.csv",
  "data/matrix/allFALSE.csv",
  "data/matrix/maleTRUE.csv",
  "data/matrix/maleFALSE.csv",
  "data/matrix/femaleTRUE.csv",
  "data/matrix/femaleFALSE.csv"
)
missing <- required[!file.exists(required)]
if (length(missing)) {
  stop(
    "Filtering inputs are missing. Complete preprocessing first:\n- ",
    paste(missing, collapse = "\n- "),
    call. = FALSE
  )
}

if (!requireNamespace("knitr", quietly = TRUE)) {
  stop("Install the knitr package before running filtering.", call. = FALSE)
}

helper_r <- tempfile(fileext = ".R")
on.exit(unlink(helper_r, force = TRUE), add = TRUE)

knitr::purl("analysis/02_filtering_helpers.Rmd", output = helper_r, quiet = TRUE)
sys.source(helper_r, envir = .GlobalEnv)

analysis_inputs <- resolve_analysis_inputs()
filter_settings <- agepattern_filter_settings
if (length(analysis_inputs$filtered_sites) != 256529L) {
  stop(
    "The 90% sample-coverage background contains ",
    length(analysis_inputs$filtered_sites),
    " CpGs; expected 256,529."
  )
}

dir.create("relevant_rds", recursive = TRUE, showWarnings = FALSE)
saveRDS(filter_settings, "relevant_rds/filter_settings_used.rds")

message("Calculating all-sample age-window statistics...")
all_results <- extractResults(
  analysis_inputs$matrices[["all_mean"]],
  analysis_inputs$matrices[["all_sd"]],
  filter_settings$sd_coefficient
)
message("Calculating male age-window statistics...")
male_results <- extractResultsParallel(
  analysis_inputs$matrices[["male_mean"]],
  analysis_inputs$matrices[["male_sd"]],
  filter_settings$sd_coefficient
)
message("Calculating female age-window statistics...")
female_results <- extractResultsParallel(
  analysis_inputs$matrices[["female_mean"]],
  analysis_inputs$matrices[["female_sd"]],
  filter_settings$sd_coefficient
)

saveRDS(all_results, "relevant_rds/all_results.rds")
saveRDS(male_results, "relevant_rds/male_results.rds")
saveRDS(female_results, "relevant_rds/female_results.rds")

select_with_active_settings <- function(results, label) {
  extract_sites(
    results,
    analysis_inputs$filtered_sites,
    label,
    filter_settings$correlation_cutoff,
    filter_settings$young_beta_change_cutoff,
    filter_settings$old_beta_change_cutoff,
    filter_settings$maximum_high_sd_age_points,
    filter_settings$use_top_100_fallback
  )
}

all_list <- convert_to_list_format(select_with_active_settings(all_results, "All"))
male_list <- convert_to_list_format(select_with_active_settings(male_results, "Male"))
female_list <- convert_to_list_format(select_with_active_settings(female_results, "Female"))

all_cpg <- unique(unlist(all_list, use.names = FALSE))
male_cpg <- unique(unlist(male_list, use.names = FALSE))
female_cpg <- unique(unlist(female_list, use.names = FALSE))

saveRDS(all_list, "relevant_rds/all_list.rds")
saveRDS(male_list, "relevant_rds/male_list.rds")
saveRDS(female_list, "relevant_rds/female_list.rds")
saveRDS(all_cpg, "relevant_rds/all_select_cpg.rds")
saveRDS(male_cpg, "relevant_rds/male_select_cpg.rds")
saveRDS(female_cpg, "relevant_rds/female_select_cpg.rds")

windows <- names(all_list)
counts <- data.frame(
  Age_Window = windows,
  All = as.integer(lengths(all_list)),
  Male = as.integer(lengths(male_list)),
  Female = as.integer(lengths(female_list)),
  check.names = FALSE
)
utils::write.csv(counts, "relevant_rds/aacpg_counts.csv", row.names = FALSE)

print(counts, row.names = FALSE)
cat(
  "\nUnique aaCpG totals:\n",
  "All: ", length(all_cpg), "\n",
  "Male: ", length(male_cpg), "\n",
  "Female: ", length(female_cpg), "\n",
  sep = ""
)

message(
  "FILTERING FINISHED\n",
  "- Settings: filter_settings.R\n",
  "- 90% background: intermediates/POST_sites_4176_samples.rds\n",
  "- Results: relevant_rds/\n",
  "- Counts: relevant_rds/aacpg_counts.csv"
)
