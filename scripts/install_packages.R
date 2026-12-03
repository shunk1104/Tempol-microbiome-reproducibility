packages <- c(
  "ggplot2", "vegan", "scales", "patchwork",
  "lme4", "lmerTest", "emmeans", "ggrepel"
)
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
cat("Required analysis packages are available.\n")
