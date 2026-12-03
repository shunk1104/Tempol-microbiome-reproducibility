# Shared configuration for the public reproducibility repository.
# Run all scripts from the repository root, or set TEMPOL_REPO_ROOT.

repo_root <- Sys.getenv("TEMPOL_REPO_ROOT", unset = getwd())
repo_root <- normalizePath(repo_root, mustWork = TRUE)

processed_dir <- file.path(repo_root, "data", "processed")
results_dir <- file.path(repo_root, "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

processed_rds <- file.path(processed_dir, "Tempol_facility_analysis_data_ASV_A_F_n195.rds")
day62_endpoint_csv <- file.path(processed_dir, "day62_cage_endpoints.csv")

assert_file <- function(path, label = basename(path)) {
  if (!file.exists(path)) {
    stop(
      label, " not found:\n", path,
      "\nSee data/processed/README.md for required inputs."
    )
  }
  invisible(path)
}

facility_levels <- LETTERS[1:6]
treatment_levels <- c("Control", "Tempol")
analysis_seed <- 20260818L
set.seed(analysis_seed)
