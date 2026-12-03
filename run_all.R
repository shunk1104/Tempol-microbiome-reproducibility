repo_root <- normalizePath(getwd(), mustWork = TRUE)
Sys.setenv(TEMPOL_REPO_ROOT = repo_root)

scripts <- c(
  "01_validate_processed_input.R",
  "02_body_weight_analysis.R",
  "03_global_microbiome_analysis.R",
  "04_response_vector_cosine_bootstrap.R",
  "05_build_figure3.R",
  "06_family_interaction_models.R",
  "07_microbiome_weight_integration.R",
  "08_control_state_context.R",
  "09_reviewer_alpha_diversity.R",
  "98_session_info.R",
  "99_verify_expected_results.R"
)

for (script in scripts) {
  cat("\n============================================================\n")
  cat("RUNNING:", script, "\n")
  cat("============================================================\n")
  source(file.path(repo_root, "scripts", script), local = new.env(parent = globalenv()))
}

cat("\nAll public-repository analysis scripts completed successfully.\n")
