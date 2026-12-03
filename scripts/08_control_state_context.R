# ============================================================
# Tempol microbiome project
# Step 12 v4: Figure 6
#
# BASELINE MICROBIOME CONTEXT
#
# FINAL DATASET:
#   n = 195 total microbiome samples
#
# Figure 6 uses A-F CONTROL mice only:
#
#   6 facilities
#   x 15 Control mice
#   = 90 mice
#
# Cage structure:
#
#   3 Control cages / facility
#   x 5 mice / cage
#   = 18 Control cages
#
# ============================================================
#
# FIGURE 6A
#
# Baseline Aitchison PCoA
#
# Mouse-level points are shown for visualization only.
#
# ============================================================
#
# FIGURE 6B
#
# Baseline family prevalence:
#
# Facility A versus pooled SPF facilities B-F.
#
# Descriptive visualization only.
#
# ============================================================
#
# FIGURE 6C
#
# Baseline compositional distinctiveness:
#
# For each facility:
#
#   distance(
#       facility centroid,
#       consensus centroid of the other five facilities
#   )
#
# Facility centroids are calculated from cage-mean ASV CLR.
#
# Facility-specific point estimates are shown WITHOUT
# individual confidence intervals.
#
# Primary inferential contrast:
#
#   distinctiveness(A)
#       -
#   mean distinctiveness(B-F)
#
# Confidence interval:
#   cage-level bootstrap
#
# P value:
#   cage-level permutation test
#
# ============================================================
#
# FIGURE 6D
#
# Baseline family-level composition:
#
# Facility A versus mean(B,C,D,E,F)
#
# Mouse family CLR
# -> cage mean
# -> cage-level linear contrast
#
# FDR controlled across tested families.
#
# ============================================================
#
# PRIMARY INFERENTIAL UNIT:
#   cage
#
# ============================================================


# ============================================================
# 0. PACKAGES
# ============================================================

required_packages <- c(
  "ggplot2",
  "patchwork",
  "ggrepel",
  "scales"
)


missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]


if (length(missing_packages) > 0L) {
  
  stop(
    "Install required package(s): ",
    paste(
      missing_packages,
      collapse = ", "
    )
  )
}


library(ggplot2)
library(patchwork)
library(ggrepel)
library(scales)


set.seed(20260818)


# ============================================================
# 1. PATHS — public repository
# ============================================================
source(file.path("scripts", "00_config.R"))
global_root <- file.path(results_dir, "global_microbiome")
step7_rds <- file.path(global_root, "objects", "global_microbiome_A_F_n195_results.rds")
assert_file(step7_rds, "Global microbiome results object")
figure_root <- file.path(results_dir, "control_state_context")
panel_dir <- file.path(figure_root, "panels")
statistics_dir <- file.path(figure_root, "statistics")
object_dir <- file.path(figure_root, "objects")
dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(statistics_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 2.

# ============================================================
# 2. CONSTANTS
# ============================================================

facility_levels <- LETTERS[1:6]


facility_labels <- c(
  A = "A (non-SPF)",
  B = "B",
  C = "C",
  D = "D",
  E = "E",
  F = "F"
)


facility_colors <- c(
  A = "#A23B3B",
  B = "#0072B2",
  C = "#009E73",
  D = "#CC79A7",
  E = "#E69F00",
  F = "#6A51A3"
)


bootstrap_number <- 20000L

permutation_number <- 20000L


base_theme <- theme_classic(
  base_size = 11
) +
  theme(
    axis.title = element_text(
      face = "bold",
      colour = "black"
    ),
    
    axis.text = element_text(
      colour = "black"
    ),
    
    axis.line = element_line(
      linewidth = 0.65,
      colour = "black"
    ),
    
    axis.ticks = element_line(
      linewidth = 0.55,
      colour = "black"
    ),
    
    legend.title = element_text(
      face = "bold"
    ),
    
    plot.margin = margin(
      8,
      12,
      8,
      8
    )
  )


# ============================================================
# 3. HELPERS
# ============================================================


# ------------------------------------------------------------
# Save PDF + PNG
# ------------------------------------------------------------

save_panel <- function(
    plot,
    filename,
    width,
    height,
    dpi = 600
) {
  
  ggsave(
    file.path(
      panel_dir,
      paste0(
        filename,
        ".pdf"
      )
    ),
    plot,
    width = width,
    height = height,
    units = "in",
    device = grDevices::pdf,
    useDingbats = FALSE,
    bg = "white"
  )
  
  
  ggsave(
    file.path(
      panel_dir,
      paste0(
        filename,
        ".png"
      )
    ),
    plot,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    bg = "white"
  )
}


# ------------------------------------------------------------
# CLR transformation
# ------------------------------------------------------------

clr_transform <- function(
    counts,
    pseudocount = 0.5
) {
  
  log_counts <- log(
    counts + pseudocount
  )
  
  
  log_counts -
    rowMeans(
      log_counts
    )
}


# ------------------------------------------------------------
# Clean taxonomy labels
# ------------------------------------------------------------

clean_taxon_name <- function(x) {
  
  x <- gsub(
    "^unclassified_",
    "Unclassified ",
    x
  )
  
  
  x <- gsub(
    "_",
    " ",
    x
  )
  
  
  tools::toTitleCase(
    x
  )
}


# ------------------------------------------------------------
# Mouse CLR -> cage mean CLR
# ------------------------------------------------------------

aggregate_clr_by_cage <- function(
    clr_matrix,
    metadata
) {
  
  cage_ids <- sort(
    unique(
      as.character(
        metadata$cage_id
      )
    )
  )
  
  
  cage_profiles <- lapply(
    cage_ids,
    function(cage_name) {
      
      sample_ids <- metadata$sample_id[
        metadata$cage_id ==
          cage_name
      ]
      
      
      if (length(sample_ids) != 5L) {
        
        stop(
          "Expected five mice in cage ",
          cage_name,
          "; found ",
          length(sample_ids),
          "."
        )
      }
      
      
      colMeans(
        clr_matrix[
          sample_ids,
          ,
          drop = FALSE
        ]
      )
    }
  )
  
  
  cage_clr <- do.call(
    rbind,
    cage_profiles
  )
  
  
  rownames(
    cage_clr
  ) <- cage_ids
  
  
  cage_meta <- metadata[
    match(
      cage_ids,
      metadata$cage_id
    ),
    c(
      "cage_id",
      "facility"
    ),
    drop = FALSE
  ]
  
  
  rownames(
    cage_meta
  ) <- cage_meta$cage_id
  
  
  list(
    clr = cage_clr,
    metadata = cage_meta
  )
}


# ------------------------------------------------------------
# Calculate facility distinctiveness
#
# Input:
# facility centroids matrix:
# rows = A-F
# columns = CLR features
# ------------------------------------------------------------

calculate_distinctiveness <- function(
    centroid_matrix
) {
  
  values <- setNames(
    numeric(
      length(
        facility_levels
      )
    ),
    facility_levels
  )
  
  
  for (
    facility_name in facility_levels
  ) {
    
    other_facilities <- setdiff(
      facility_levels,
      facility_name
    )
    
    
    other_consensus <- colMeans(
      centroid_matrix[
        other_facilities,
        ,
        drop = FALSE
      ]
    )
    
    
    values[
      facility_name
    ] <- sqrt(
      sum(
        (
          centroid_matrix[
            facility_name,
          ] -
            other_consensus
        )^2
      )
    )
  }
  
  
  values
}


# ------------------------------------------------------------
# Primary contrast
#
# A distinctiveness - mean(B-F)
# ------------------------------------------------------------

calculate_A_vs_SPF_difference <- function(
    distinctiveness_values
) {
  
  as.numeric(
    distinctiveness_values[
      "A"
    ] -
      mean(
        distinctiveness_values[
          c(
            "B",
            "C",
            "D",
            "E",
            "F"
          )
        ]
      )
  )
}


# ------------------------------------------------------------
# Cage-level family contrast
#
# A - mean(B-F)
# ------------------------------------------------------------

fit_A_vs_SPF_contrast <- function(
    clr_matrix,
    metadata
) {
  
  metadata$facility <- factor(
    as.character(
      metadata$facility
    ),
    levels = facility_levels
  )
  
  
  design <- model.matrix(
    ~ 0 + facility,
    data = metadata
  )
  
  
  expected_columns <- paste0(
    "facility",
    facility_levels
  )
  
  
  if (
    !identical(
      colnames(
        design
      ),
      expected_columns
    )
  ) {
    
    stop(
      "Unexpected design-matrix columns."
    )
  }
  
  
  contrast_vector <- c(
    1,
    rep(
      -1 / 5,
      5
    )
  )
  
  
  names(
    contrast_vector
  ) <- expected_columns
  
  
  result_list <- vector(
    "list",
    ncol(
      clr_matrix
    )
  )
  
  
  for (
    j in seq_len(
      ncol(
        clr_matrix
      )
    )
  ) {
    
    response <- as.numeric(
      clr_matrix[
        ,
        j
      ]
    )
    
    
    fit <- lm.fit(
      x = design,
      y = response
    )
    
    
    residual_df <-
      length(response) -
      fit$rank
    
    
    residual_variance <-
      sum(
        fit$residuals^2
      ) /
      residual_df
    
    
    covariance_matrix <-
      solve(
        crossprod(
          design
        )
      ) *
      residual_variance
    
    
    estimate <- as.numeric(
      sum(
        contrast_vector *
          fit$coefficients
      )
    )
    
    
    standard_error <- sqrt(
      as.numeric(
        t(
          contrast_vector
        ) %*%
          covariance_matrix %*%
          contrast_vector
      )
    )
    
    
    t_ratio <-
      estimate /
      standard_error
    
    
    p_value <- 2 *
      pt(
        abs(
          t_ratio
        ),
        df = residual_df,
        lower.tail = FALSE
      )
    
    
    critical_value <- qt(
      0.975,
      df = residual_df
    )
    
    
    result_list[[j]] <- data.frame(
      
      family =
        colnames(
          clr_matrix
        )[j],
      
      estimate =
        estimate,
      
      SE =
        standard_error,
      
      df =
        residual_df,
      
      lower_CL =
        estimate -
        critical_value *
        standard_error,
      
      upper_CL =
        estimate +
        critical_value *
        standard_error,
      
      t_ratio =
        t_ratio,
      
      p_value =
        p_value,
      
      stringsAsFactors = FALSE
    )
  }
  
  
  results <- do.call(
    rbind,
    result_list
  )
  
  
  results$q_value <- p.adjust(
    results$p_value,
    method = "BH"
  )
  
  
  results
}


# ============================================================
# 4. LOAD STEP 7 OBJECT
# ============================================================

result <- readRDS(
  step7_rds
)


required_objects <- c(
  "metadata",
  "asv_counts",
  "family_counts"
)


missing_objects <- setdiff(
  required_objects,
  names(result)
)


if (length(missing_objects) > 0L) {
  
  stop(
    "Step 7 object lacks: ",
    paste(
      missing_objects,
      collapse = ", "
    )
  )
}


metadata <- result[["metadata"]]


asv_counts <- as.matrix(
  result[["asv_counts"]]
)


family_counts <- as.matrix(
  result[["family_counts"]]
)


metadata$sample_id <- as.character(
  metadata$sample_id
)


metadata$facility <- as.character(
  metadata$facility
)


metadata$treatment <- as.character(
  metadata$treatment
)


metadata$cage_id <- as.character(
  metadata$cage_id
)


# ============================================================
# 5. CONTROL DATA ONLY
# ============================================================

control_keep <-
  metadata$facility %in%
  facility_levels &
  metadata$treatment ==
  "Control"


control_meta <- metadata[
  control_keep,
  ,
  drop = FALSE
]


control_meta$facility <- factor(
  control_meta$facility,
  levels = facility_levels
)


if (nrow(control_meta) != 90L) {
  
  stop(
    "Expected 90 A-F Control mice; found ",
    nrow(control_meta),
    "."
  )
}


cage_sizes <- table(
  control_meta$cage_id
)


if (
  length(
    cage_sizes
  ) != 18L
) {
  
  stop(
    "Expected 18 Control cages."
  )
}


if (
  any(
    cage_sizes != 5L
  )
) {
  
  stop(
    "Expected exactly five mice per Control cage."
  )
}


control_cage_design <- unique(
  control_meta[
    ,
    c(
      "cage_id",
      "facility"
    ),
    drop = FALSE
  ]
)


control_cage_design$facility <- factor(
  control_cage_design$facility,
  levels = facility_levels
)


cages_per_facility <- table(
  control_cage_design$facility
)


if (
  any(
    cages_per_facility != 3L
  )
) {
  
  stop(
    "Expected exactly three Control cages per facility."
  )
}


cat("\n")
cat("====================================================\n")
cat("FIGURE 6 INPUT QC\n")
cat("====================================================\n")


cat(
  "Control mice:",
  nrow(
    control_meta
  ),
  "\n"
)


cat(
  "Control cages:",
  length(
    cage_sizes
  ),
  "\n"
)


print(
  cages_per_facility
)


# ============================================================
# 6. ALIGN MATRICES
# ============================================================

if (
  !setequal(
    rownames(
      asv_counts
    ),
    metadata$sample_id
  )
) {
  
  stop(
    "ASV count IDs do not match metadata."
  )
}


if (
  !setequal(
    rownames(
      family_counts
    ),
    metadata$sample_id
  )
) {
  
  stop(
    "Family count IDs do not match metadata."
  )
}


control_asv_counts <- asv_counts[
  control_meta$sample_id,
  ,
  drop = FALSE
]


control_family_counts <- family_counts[
  control_meta$sample_id,
  ,
  drop = FALSE
]


# ============================================================
# 7. ASV FILTER
# ============================================================

asv_prevalence <- colMeans(
  control_asv_counts > 0
)


keep_asv <-
  asv_prevalence >= 0.10


if (
  sum(
    keep_asv
  ) < 2L
) {
  
  stop(
    "Too few ASVs passed baseline filtering."
  )
}


cat(
  "\nASVs retained for Aitchison:",
  sum(
    keep_asv
  ),
  "\n"
)


control_asv_clr <- clr_transform(
  control_asv_counts[
    ,
    keep_asv,
    drop = FALSE
  ],
  pseudocount = 0.5
)


# ============================================================
# 8. FIGURE 6A
# BASELINE AITCHISON PCoA
# ============================================================

aitchison_distance <- dist(
  control_asv_clr,
  method = "euclidean"
)


pcoa <- cmdscale(
  aitchison_distance,
  k = 2,
  eig = TRUE
)


positive_eigenvalues <- pcoa$eig[
  pcoa$eig > 0
]


axis_variance <- 100 *
  pcoa$eig[
    1:2
  ] /
  sum(
    positive_eigenvalues
  )


pcoa_data <- data.frame(
  
  sample_id =
    rownames(
      pcoa$points
    ),
  
  PCoA1 =
    pcoa$points[
      ,
      1
    ],
  
  PCoA2 =
    pcoa$points[
      ,
      2
    ],
  
  stringsAsFactors = FALSE
)


pcoa_data <- merge(
  pcoa_data,
  control_meta[
    ,
    c(
      "sample_id",
      "facility",
      "cage_id"
    ),
    drop = FALSE
  ],
  by = "sample_id",
  all.x = TRUE,
  sort = FALSE
)


pcoa_data$facility <- factor(
  pcoa_data$facility,
  levels = facility_levels
)


figure_6A <- ggplot(
  pcoa_data,
  aes(
    PCoA1,
    PCoA2,
    colour = facility
  )
) +
  
  stat_ellipse(
    aes(
      group = facility
    ),
    type = "norm",
    level = 0.95,
    linewidth = 0.9,
    show.legend = FALSE
  ) +
  
  geom_point(
    size = 2.4,
    alpha = 0.75
  ) +
  
  scale_colour_manual(
    values = facility_colors,
    labels = facility_labels
  ) +
  
  labs(
    x = sprintf(
      "Aitchison PCoA1 (%.1f%%)",
      axis_variance[1]
    ),
    
    y = sprintf(
      "Aitchison PCoA2 (%.1f%%)",
      axis_variance[2]
    ),
    
    colour = "Facility"
  ) +
  
  coord_equal() +
  
  base_theme


save_panel(
  figure_6A,
  "Figure_6A_baseline_Aitchison_PCoA",
  6.3,
  5.2
)


# ============================================================
# 9. CAGE-MEAN ASV CLR
# ============================================================

control_cage_asv <- aggregate_clr_by_cage(
  control_asv_clr,
  control_meta
)


cage_asv_clr <-
  control_cage_asv$clr


cage_asv_meta <-
  control_cage_asv$metadata


cage_asv_meta$facility <- factor(
  cage_asv_meta$facility,
  levels = facility_levels
)


if (
  nrow(
    cage_asv_clr
  ) != 18L
) {
  
  stop(
    "Expected 18 cage-level ASV CLR profiles."
  )
}


# ============================================================
# 10. OBSERVED FACILITY CENTROIDS
# ============================================================

facility_centroids <- matrix(
  NA_real_,
  nrow = 6L,
  ncol = ncol(
    cage_asv_clr
  ),
  dimnames = list(
    facility_levels,
    colnames(
      cage_asv_clr
    )
  )
)


for (
  facility_name in facility_levels
) {
  
  facility_rows <- which(
    cage_asv_meta$facility ==
      facility_name
  )
  
  
  if (
    length(
      facility_rows
    ) != 3L
  ) {
    
    stop(
      "Expected 3 cages in facility ",
      facility_name,
      "."
    )
  }
  
  
  facility_centroids[
    facility_name,
  ] <- colMeans(
    cage_asv_clr[
      facility_rows,
      ,
      drop = FALSE
    ]
  )
}


# ============================================================
# 11. OBSERVED DISTINCTIVENESS
# ============================================================

observed_distinctiveness <-
  calculate_distinctiveness(
    facility_centroids
  )


observed_difference <-
  calculate_A_vs_SPF_difference(
    observed_distinctiveness
  )


# ============================================================
# 12. CAGE BOOTSTRAP FOR PRIMARY DIFFERENCE
#
# Resample three cages WITH replacement within each facility.
#
# Bootstrap is used ONLY for the CI of:
#
#   A distinctiveness - mean(B-F)
#
# ============================================================

bootstrap_difference <- rep(
  NA_real_,
  bootstrap_number
)


set.seed(20260818)


for (
  b in seq_len(
    bootstrap_number
  )
) {
  
  bootstrap_centroids <- matrix(
    NA_real_,
    nrow = 6L,
    ncol = ncol(
      cage_asv_clr
    ),
    dimnames = list(
      facility_levels,
      colnames(
        cage_asv_clr
      )
    )
  )
  
  
  for (
    facility_name in facility_levels
  ) {
    
    facility_rows <- which(
      cage_asv_meta$facility ==
        facility_name
    )
    
    
    sampled_rows <- sample(
      facility_rows,
      size = 3L,
      replace = TRUE
    )
    
    
    bootstrap_centroids[
      facility_name,
    ] <- colMeans(
      cage_asv_clr[
        sampled_rows,
        ,
        drop = FALSE
      ]
    )
  }
  
  
  bootstrap_distinctiveness <-
    calculate_distinctiveness(
      bootstrap_centroids
    )
  
  
  bootstrap_difference[b] <-
    calculate_A_vs_SPF_difference(
      bootstrap_distinctiveness
    )
}


if (
  any(
    !is.finite(
      bootstrap_difference
    )
  )
) {
  
  stop(
    "Non-finite bootstrap value detected."
  )
}


# ------------------------------------------------------------
# Percentile bootstrap CI
#
# Note:
# Only the contrast CI is reported.
# We do NOT construct facility-specific CIs.
# ------------------------------------------------------------

difference_ci <- as.numeric(
  quantile(
    bootstrap_difference,
    probs = c(
      0.025,
      0.975
    ),
    names = FALSE
  )
)


# ============================================================
# 13. CAGE-LEVEL PERMUTATION TEST
#
# Null:
# facility labels are exchangeable among the 18 cage profiles.
#
# Each permutation retains:
#   3 cages assigned to each facility.
#
# Test statistic:
#
#   A distinctiveness - mean(B-F)
#
# ============================================================

permutation_difference <- rep(
  NA_real_,
  permutation_number
)


original_facility_labels <- rep(
  facility_levels,
  each = 3L
)


if (
  length(
    original_facility_labels
  ) != nrow(
    cage_asv_clr
  )
) {
  
  stop(
    "Permutation label length mismatch."
  )
}


set.seed(20260819)


for (
  p in seq_len(
    permutation_number
  )
) {
  
  permuted_labels <- sample(
    original_facility_labels,
    replace = FALSE
  )
  
  
  permuted_centroids <- matrix(
    NA_real_,
    nrow = 6L,
    ncol = ncol(
      cage_asv_clr
    ),
    dimnames = list(
      facility_levels,
      colnames(
        cage_asv_clr
      )
    )
  )
  
  
  for (
    facility_name in facility_levels
  ) {
    
    facility_rows <- which(
      permuted_labels ==
        facility_name
    )
    
    
    permuted_centroids[
      facility_name,
    ] <- colMeans(
      cage_asv_clr[
        facility_rows,
        ,
        drop = FALSE
      ]
    )
  }
  
  
  permuted_distinctiveness <-
    calculate_distinctiveness(
      permuted_centroids
    )
  
  
  permutation_difference[p] <-
    calculate_A_vs_SPF_difference(
      permuted_distinctiveness
    )
}


if (
  any(
    !is.finite(
      permutation_difference
    )
  )
) {
  
  stop(
    "Non-finite permutation statistic detected."
  )
}


# ------------------------------------------------------------
# One-sided:
# Is A MORE distinctive than mean(B-F)?
# ------------------------------------------------------------

permutation_p_one_sided <-
  (
    sum(
      permutation_difference >=
        observed_difference
    ) +
      1
  ) /
  (
    permutation_number +
      1
  )


# ------------------------------------------------------------
# Two-sided
# ------------------------------------------------------------

permutation_p_two_sided <-
  (
    sum(
      abs(
        permutation_difference
      ) >=
        abs(
          observed_difference
        )
    ) +
      1
  ) /
  (
    permutation_number +
      1
  )


# ============================================================
# 14. DISTINCTIVENESS SUMMARY
# ============================================================

distinctiveness_summary <- data.frame(
  
  facility =
    facility_levels,
  
  estimate =
    as.numeric(
      observed_distinctiveness[
        facility_levels
      ]
    ),
  
  stringsAsFactors = FALSE
)


distinctiveness_test <- data.frame(
  
  comparison =
    "A distinctiveness minus mean(B-F)",
  
  estimate =
    observed_difference,
  
  bootstrap_lower_95 =
    difference_ci[1],
  
  bootstrap_upper_95 =
    difference_ci[2],
  
  permutation_p_one_sided =
    permutation_p_one_sided,
  
  permutation_p_two_sided =
    permutation_p_two_sided,
  
  bootstrap_iterations =
    bootstrap_number,
  
  permutation_iterations =
    permutation_number,
  
  stringsAsFactors = FALSE
)


write.csv(
  distinctiveness_summary,
  file.path(
    statistics_dir,
    "Figure_6C_facility_distinctiveness_point_estimates.csv"
  ),
  row.names = FALSE
)


write.csv(
  distinctiveness_test,
  file.path(
    statistics_dir,
    "Figure_6C_A_vs_mean_B_F_inference.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 15. FIGURE 6C
#
# Facility point estimates only
#
# Inferential result displayed for A vs mean(B-F).
# ============================================================

distinctiveness_summary$facility_label <- factor(
  facility_labels[
    distinctiveness_summary$facility
  ],
  levels = unname(
    facility_labels
  )
)


distinctiveness_summary$plot_group <- ifelse(
  distinctiveness_summary$facility ==
    "A",
  "A",
  "SPF"
)


SPF_mean_distinctiveness <- mean(
  observed_distinctiveness[
    c(
      "B",
      "C",
      "D",
      "E",
      "F"
    )
  ]
)


inference_label <- paste0(
  "A - mean(B-F) = ",
  sprintf(
    "%.2f",
    observed_difference
  ),
  "\n95% bootstrap CI ",
  sprintf(
    "%.2f",
    difference_ci[1]
  ),
  " to ",
  sprintf(
    "%.2f",
    difference_ci[2]
  ),
  "\nPermutation P = ",
  format.pval(
    permutation_p_two_sided,
    digits = 2,
    eps = 0.0001
  )
)


figure_6C <- ggplot(
  distinctiveness_summary,
  aes(
    estimate,
    facility_label
  )
) +
  
  geom_vline(
    xintercept =
      SPF_mean_distinctiveness,
    linetype = "dashed",
    colour = "grey60",
    linewidth = 0.7
  ) +
  
  geom_segment(
    aes(
      x = 0,
      xend = estimate,
      yend = facility_label
    ),
    linewidth = 0.9,
    colour = "grey80"
  ) +
  
  geom_point(
    aes(
      colour = plot_group
    ),
    size = 4.2
  ) +
  
  geom_text(
    aes(
      x =
        estimate +
        0.8,
      label =
        sprintf(
          "%.1f",
          estimate
        )
    ),
    hjust = 0,
    size = 3.2,
    fontface = "bold"
  ) +
  
  annotate(
    "text",
    x =
      max(
        distinctiveness_summary$estimate
      ) *
      0.98,
    y = 6.65,
    label =
      inference_label,
    hjust = 1,
    vjust = 1,
    size = 3.1
  ) +
  
  scale_colour_manual(
    values = c(
      A = "#A23B3B",
      SPF = "#234A67"
    )
  ) +
  
  scale_x_continuous(
    limits = c(
      0,
      max(
        distinctiveness_summary$estimate
      ) *
        1.30
    ),
    expand = expansion(
      mult = c(
        0,
        0
      )
    )
  ) +
  
  labs(
    x = paste0(
      "Baseline compositional distinctiveness\n",
      "(Aitchison distance to other-facility consensus)"
    ),
    y = NULL
  ) +
  
  base_theme +
  
  theme(
    legend.position = "none",
    axis.text.y = element_text(
      face = "bold"
    )
  )


save_panel(
  figure_6C,
  "Figure_6C_baseline_compositional_distinctiveness",
  6.3,
  4.8
)


# ============================================================
# 16. FAMILY FILTER FOR FIGURES 6B AND 6D
#
# Control mice only
#
# prevalence >= 10%
# mean relative abundance >= 0.01%
# ============================================================

control_family_library <- rowSums(
  control_family_counts
)


if (
  any(
    control_family_library <= 0
  )
) {
  
  stop(
    "A Control sample has zero family-level reads."
  )
}


control_family_ra <-
  control_family_counts /
  control_family_library


family_prevalence_all <- colMeans(
  control_family_counts > 0
)


family_mean_percent <- 100 *
  colMeans(
    control_family_ra
  )


keep_family <-
  family_prevalence_all >= 0.10 &
  family_mean_percent >= 0.01


cat(
  "\nFamilies retained for Figure 6B/D:",
  sum(
    keep_family
  ),
  "\n"
)


if (
  sum(
    keep_family
  ) < 2L
) {
  
  stop(
    "Too few families passed the baseline family filter."
  )
}


# ============================================================
# 17. FIGURE 6B
# A VS SPF B-F FAMILY PREVALENCE
# ============================================================

A_sample_ids <- control_meta$sample_id[
  control_meta$facility ==
    "A"
]


SPF_sample_ids <- control_meta$sample_id[
  control_meta$facility %in%
    c(
      "B",
      "C",
      "D",
      "E",
      "F"
    )
]


family_names_filtered <- colnames(
  control_family_counts
)[
  keep_family
]


prevalence_A <- 100 *
  colMeans(
    control_family_counts[
      A_sample_ids,
      family_names_filtered,
      drop = FALSE
    ] > 0
  )


prevalence_SPF <- 100 *
  colMeans(
    control_family_counts[
      SPF_sample_ids,
      family_names_filtered,
      drop = FALSE
    ] > 0
  )


prevalence_data <- data.frame(
  
  family =
    family_names_filtered,
  
  prevalence_A =
    as.numeric(
      prevalence_A[
        family_names_filtered
      ]
    ),
  
  prevalence_SPF =
    as.numeric(
      prevalence_SPF[
        family_names_filtered
      ]
    ),
  
  prevalence_difference =
    as.numeric(
      prevalence_A[
        family_names_filtered
      ] -
        prevalence_SPF[
          family_names_filtered
        ]
    ),
  
  mean_percent =
    as.numeric(
      family_mean_percent[
        family_names_filtered
      ]
    ),
  
  stringsAsFactors = FALSE
)


prevalence_data$family_label <- clean_taxon_name(
  prevalence_data$family
)


label_number <- min(
  8L,
  nrow(
    prevalence_data
  )
)


label_indices <- head(
  order(
    abs(
      prevalence_data$prevalence_difference
    ),
    decreasing = TRUE
  ),
  label_number
)


prevalence_data$label <- ""


prevalence_data$label[
  label_indices
] <- prevalence_data$family_label[
  label_indices
]


write.csv(
  prevalence_data,
  file.path(
    statistics_dir,
    "Figure_6B_A_vs_SPF_family_prevalence.csv"
  ),
  row.names = FALSE
)


prevalence_limit <- max(
  abs(
    prevalence_data$prevalence_difference
  )
)


figure_6B <- ggplot(
  prevalence_data,
  aes(
    prevalence_SPF,
    prevalence_A
  )
) +
  
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.7
  ) +
  
  geom_point(
    aes(
      colour = prevalence_difference,
      size = mean_percent
    ),
    alpha = 0.82
  ) +
  
  ggrepel::geom_text_repel(
    aes(
      label = label
    ),
    size = 3,
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.20,
    min.segment.length = 0,
    show.legend = FALSE
  ) +
  
  scale_colour_gradient2(
    low = "#2166AC",
    mid = "grey80",
    high = "#B2182B",
    midpoint = 0,
    limits = c(
      -prevalence_limit,
      prevalence_limit
    ),
    name = paste0(
      "A - SPF B-F\n",
      "prevalence"
    )
  ) +
  
  scale_size_continuous(
    trans = "sqrt",
    range = c(
      2.5,
      10
    ),
    name = paste0(
      "Mean relative\n",
      "abundance (%)"
    )
  ) +
  
  scale_x_continuous(
    limits = c(
      0,
      100
    ),
    breaks = seq(
      0,
      100,
      25
    ),
    expand = expansion(
      mult = 0.03
    )
  ) +
  
  scale_y_continuous(
    limits = c(
      0,
      100
    ),
    breaks = seq(
      0,
      100,
      25
    ),
    expand = expansion(
      mult = 0.03
    )
  ) +
  
  labs(
    x = "Prevalence in Control mice from SPF facilities B-F (%)",
    y = "Prevalence in Control mice from facility A (%)"
  ) +
  
  coord_equal() +
  
  base_theme


save_panel(
  figure_6B,
  "Figure_6B_A_vs_SPF_family_prevalence",
  6.6,
  5.3
)


# ============================================================
# 18. FAMILY CLR
# ============================================================

control_family_clr <- clr_transform(
  control_family_counts[
    ,
    keep_family,
    drop = FALSE
  ],
  pseudocount = 0.5
)


control_cage_family <- aggregate_clr_by_cage(
  control_family_clr,
  control_meta
)


cage_family_clr <-
  control_cage_family$clr


cage_family_meta <-
  control_cage_family$metadata


cage_family_meta$facility <- factor(
  cage_family_meta$facility,
  levels = facility_levels
)


if (
  nrow(
    cage_family_clr
  ) != 18L
) {
  
  stop(
    "Expected 18 cage-level family CLR profiles."
  )
}


# ============================================================
# 19. A VS MEAN(B-F) FAMILY CONTRAST
# ============================================================

family_contrast <- fit_A_vs_SPF_contrast(
  cage_family_clr,
  cage_family_meta
)


family_contrast$prevalence_percent <- 100 *
  family_prevalence_all[
    family_contrast$family
  ]


family_contrast$mean_percent <-
  family_mean_percent[
    family_contrast$family
  ]


family_contrast <- family_contrast[
  order(
    family_contrast$q_value,
    -abs(
      family_contrast$estimate
    )
  ),
  ,
  drop = FALSE
]


write.csv(
  family_contrast,
  file.path(
    statistics_dir,
    "Figure_6D_A_vs_mean_B_F_family_CLR_complete.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 20. FIGURE 6D DISPLAY SET
# ============================================================

significant_family_contrast <- family_contrast[
  family_contrast$q_value <
    0.05,
  ,
  drop = FALSE
]


if (
  nrow(
    significant_family_contrast
  ) > 0L
) {
  
  display_family_contrast <-
    significant_family_contrast
  
  
  display_status <-
    "FDR-significant baseline differences"
  
} else {
  
  exploratory_family_contrast <- family_contrast[
    family_contrast$q_value <
      0.10,
    ,
    drop = FALSE
  ]
  
  
  if (
    nrow(
      exploratory_family_contrast
    ) > 0L
  ) {
    
    display_family_contrast <-
      exploratory_family_contrast
    
    
    display_status <-
      "Exploratory baseline differences (FDR q < 0.10)"
    
  } else {
    
    display_family_contrast <- head(
      family_contrast,
      8L
    )
    
    
    display_status <-
      "Lowest-FDR baseline differences"
  }
}


if (
  nrow(
    display_family_contrast
  ) > 12L
) {
  
  display_family_contrast <- head(
    display_family_contrast,
    12L
  )
}


display_family_contrast$family_label <- clean_taxon_name(
  display_family_contrast$family
)


display_family_contrast$direction <- ifelse(
  display_family_contrast$estimate >
    0,
  "Higher in A",
  "Lower in A"
)


display_family_contrast$family_label <- factor(
  display_family_contrast$family_label,
  levels =
    display_family_contrast$family_label[
      order(
        display_family_contrast$estimate
      )
    ]
)


display_family_contrast$q_label <- ifelse(
  display_family_contrast$q_value <
    0.001,
  "q<0.001",
  sprintf(
    "q=%.3f",
    display_family_contrast$q_value
  )
)


write.csv(
  display_family_contrast,
  file.path(
    statistics_dir,
    "Figure_6D_displayed_families.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 21. FIGURE 6D
# ============================================================

x_range <- range(
  c(
    display_family_contrast$lower_CL,
    display_family_contrast$upper_CL
  )
)


label_padding <- 0.05 *
  diff(
    x_range
  )


if (
  !is.finite(
    label_padding
  ) ||
  label_padding <= 0
) {
  
  label_padding <- 0.1
}


display_family_contrast$label_x <- ifelse(
  display_family_contrast$estimate >
    0,
  display_family_contrast$upper_CL +
    label_padding,
  display_family_contrast$lower_CL -
    label_padding
)


display_family_contrast$label_hjust <- ifelse(
  display_family_contrast$estimate >
    0,
  0,
  1
)


figure_6D <- ggplot(
  display_family_contrast,
  aes(
    estimate,
    family_label
  )
) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.7
  ) +
  
  geom_errorbar(
    aes(
      xmin = lower_CL,
      xmax = upper_CL
    ),
    orientation = "y",
    width = 0.15,
    linewidth = 0.85,
    colour = "#234A67"
  ) +
  
  geom_point(
    aes(
      colour = direction
    ),
    size = 3.5
  ) +
  
  geom_text(
    aes(
      x = label_x,
      label = q_label,
      hjust = label_hjust
    ),
    size = 3.0,
    colour = "black"
  ) +
  
  scale_colour_manual(
    values = c(
      "Higher in A" = "#A23B3B",
      "Lower in A" = "#2166AC"
    )
  ) +
  
  scale_x_continuous(
    expand = expansion(
      mult = c(
        0.22,
        0.22
      )
    )
  ) +
  
  labs(
    x = paste0(
      "Baseline cage-level CLR difference\n",
      "A - mean(B,C,D,E,F)"
    ),
    y = NULL,
    colour = NULL,
    subtitle = display_status
  ) +
  
  base_theme +
  
  theme(
    legend.position = "top",
    
    axis.text.y = element_text(
      face = "italic"
    ),
    
    plot.subtitle = element_text(
      size = 9
    )
  )


figure_6D_height <- max(
  4.4,
  2.0 +
    0.32 *
    nrow(
      display_family_contrast
    )
)


save_panel(
  figure_6D,
  "Figure_6D_A_vs_SPF_cage_family_CLR",
  6.4,
  figure_6D_height
)


# ============================================================
# 22. COMBINED FIGURE 6
# ============================================================

combined_figure <- (
  figure_6A |
    figure_6B
) /
  (
    figure_6C |
      figure_6D
  ) +
  
  plot_layout(
    widths = c(
      1,
      1
    ),
    heights = c(
      1,
      1
    )
  ) +
  
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.tag = element_text(
        face = "bold",
        size = 17
      )
    )
  )


combined_height <- max(
  10,
  figure_6D_height +
    5.5
)


ggsave(
  file.path(
    figure_root,
    "Figure_6_FINAL_n195.pdf"
  ),
  combined_figure,
  width = 12.5,
  height = combined_height,
  units = "in",
  device = grDevices::pdf,
  useDingbats = FALSE,
  bg = "white"
)


ggsave(
  file.path(
    figure_root,
    "Figure_6_FINAL_n195.png"
  ),
  combined_figure,
  width = 12.5,
  height = combined_height,
  units = "in",
  dpi = 600,
  bg = "white"
)


# ============================================================
# 23. SAVE OBJECT
# ============================================================

saveRDS(
  list(
    
    control_metadata =
      control_meta,
    
    ASV_filter =
      keep_asv,
    
    control_ASV_CLR =
      control_asv_clr,
    
    cage_ASV_CLR =
      cage_asv_clr,
    
    PCoA =
      pcoa,
    
    PCoA_data =
      pcoa_data,
    
    facility_centroids =
      facility_centroids,
    
    observed_distinctiveness =
      observed_distinctiveness,
    
    observed_A_vs_SPF_difference =
      observed_difference,
    
    bootstrap_difference =
      bootstrap_difference,
    
    permutation_difference =
      permutation_difference,
    
    distinctiveness_summary =
      distinctiveness_summary,
    
    distinctiveness_test =
      distinctiveness_test,
    
    family_filter =
      keep_family,
    
    prevalence_data =
      prevalence_data,
    
    control_family_CLR =
      control_family_clr,
    
    cage_family_CLR =
      cage_family_clr,
    
    family_contrast =
      family_contrast,
    
    displayed_family_contrast =
      display_family_contrast,
    
    figure_6A =
      figure_6A,
    
    figure_6B =
      figure_6B,
    
    figure_6C =
      figure_6C,
    
    figure_6D =
      figure_6D,
    
    combined_figure =
      combined_figure
    
  ),
  
  file.path(
    object_dir,
    "Figure_6_baseline_context_n195_v4_results.rds"
  ),
  
  compress = "xz"
)


# ============================================================
# 24. FINAL REPORT
# ============================================================

cat("\n")
cat("====================================================\n")
cat("STEP 12 v4 — FIGURE 6 — BASELINE CONTEXT\n")
cat("====================================================\n")


cat(
  "Control mice:",
  nrow(
    control_meta
  ),
  "\n"
)


cat(
  "Control cages:",
  nrow(
    cage_asv_meta
  ),
  "\n"
)


cat(
  "ASVs retained:",
  sum(
    keep_asv
  ),
  "\n"
)


cat(
  "Families retained:",
  sum(
    keep_family
  ),
  "\n"
)


cat("\n")
cat("FACILITY DISTINCTIVENESS POINT ESTIMATES\n")
cat("---------------------------------------------\n")


print(
  distinctiveness_summary,
  row.names = FALSE,
  digits = 5
)


cat("\n")
cat("PRIMARY A-vs-SPF DISTINCTIVENESS TEST\n")
cat("---------------------------------------------\n")


print(
  distinctiveness_test,
  row.names = FALSE,
  digits = 5
)


cat("\n")
cat("FAMILY A-vs-SPF CONTRAST SUMMARY\n")
cat("---------------------------------------------\n")


cat(
  "Families tested:",
  nrow(
    family_contrast
  ),
  "\n"
)


cat(
  "FDR q<0.05:",
  sum(
    family_contrast$q_value <
      0.05,
    na.rm = TRUE
  ),
  "\n"
)


cat(
  "FDR q<0.10:",
  sum(
    family_contrast$q_value <
      0.10,
    na.rm = TRUE
  ),
  "\n"
)


cat("\n")
cat("TOP BASELINE FAMILY DIFFERENCES\n")
cat("---------------------------------------------\n")


print(
  head(
    family_contrast[
      ,
      c(
        "family",
        "estimate",
        "lower_CL",
        "upper_CL",
        "p_value",
        "q_value",
        "prevalence_percent",
        "mean_percent"
      ),
      drop = FALSE
    ],
    20L
  ),
  row.names = FALSE,
  digits = 4
)


cat("\n")
cat("MOST PREVALENCE-DISCORDANT FAMILIES\n")
cat("---------------------------------------------\n")


prevalence_report <- prevalence_data[
  order(
    abs(
      prevalence_data$prevalence_difference
    ),
    decreasing = TRUE
  ),
  ,
  drop = FALSE
]


print(
  head(
    prevalence_report[
      ,
      c(
        "family",
        "prevalence_A",
        "prevalence_SPF",
        "prevalence_difference",
        "mean_percent"
      ),
      drop = FALSE
    ],
    12L
  ),
  row.names = FALSE,
  digits = 4
)


cat(
  "\nFinal Figure:\n",
  normalizePath(
    file.path(
      figure_root,
      "Figure_6_FINAL_n195.pdf"
    )
  ),
  "\n",
  sep = ""
)


cat(
  "\nPanels:\n",
  normalizePath(
    panel_dir
  ),
  "\n",
  sep = ""
)


cat(
  "\nStatistics:\n",
  normalizePath(
    statistics_dir
  ),
  "\n",
  sep = ""
)


cat("\n")
cat("====================================================\n")
cat("STEP 12 v4 COMPLETE — FIGURE 6 CREATED\n")
cat("====================================================\n")