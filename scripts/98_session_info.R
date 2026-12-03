# Record the R session used for the reproducibility run.
project_root <- Sys.getenv("TEMPOL_REPO_ROOT", unset = "")
if (!nzchar(project_root)) {
  project_root <- normalizePath(getwd(), mustWork = TRUE)
}

dir.create(file.path(project_root, "results"), recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(project_root, "results", "sessionInfo.txt"))
cat("Session information saved to results/sessionInfo.txt\n")
