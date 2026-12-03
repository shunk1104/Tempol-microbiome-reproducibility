# ============================================================
# Tempol microbiome pipeline v7
# Step 8d: FINALIZE FIGURE 3
#
# FINAL n = 195
# A-F experimental mice = 180
# 36 cages, 5 mice/cage
#
# Figure 3A
#   Family-level Bray-Curtis PCoA
#   Control -> Tempol centroid vectors
#
# Figure 3B
#   Facility-specific Bray-Curtis remodeling magnitude
#   Cage-level bootstrap 95% CI
#
# Figure 3C
#   Pairwise cosine similarity of Tempol-response vectors
#   mouse CLR -> cage mean CLR -> facility response vector
#
# Figure 3D
#   Cage-level Shannon diversity
#
# IMPORTANT:
#   Global Facility x Treatment inference comes from the
#   cage-level PERMANOVA generated in Step 7.
#
#   The A-vs-SPF response-direction contrast is summarized
#   by bootstrap estimate and 95% CI; no post-hoc permutation
#   P-value is added here.
# ============================================================


# ------------------------------------------------------------
# 0. Packages
# ------------------------------------------------------------

required_packages <- c(
  "ggplot2",
  "vegan",
  "scales",
  "patchwork"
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
    paste(missing_packages, collapse = ", ")
  )
}

library(ggplot2)
library(vegan)
library(scales)
library(patchwork)

set.seed(20260818)


# ------------------------------------------------------------
# 1. Paths — public repository
# ------------------------------------------------------------
source(file.path("scripts", "00_config.R"))
global_root <- file.path(results_dir, "global_microbiome")
step7_rds <- file.path(global_root, "objects", "global_microbiome_A_F_n195_results.rds")
cosine_rds <- file.path(results_dir, "response_vector", "final_cosine_bootstrap_results.rds")
assert_file(step7_rds, "Global microbiome results object")
assert_file(cosine_rds, "Response-vector bootstrap object")
result <- readRDS(step7_rds)
cosine_result <- readRDS(cosine_rds)
figure_root <- file.path(results_dir, "figure3")
panel_dir <- file.path(figure_root, "panels")
statistics_dir <- file.path(figure_root, "statistics")
object_dir <- file.path(figure_root, "objects")
dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(statistics_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Constants
# ------------------------------------------------------------

facility_levels <- LETTERS[1:6]

treatment_levels <- c(
  "Control",
  "Tempol"
)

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

status_colors <- c(
  "non-SPF" = "#A23B3B",
  "SPF" = "#183B56"
)

treatment_colors <- c(
  Control = "#0072B2",
  Tempol = "#D55E00"
)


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


# ------------------------------------------------------------
# 3. Helpers
# ------------------------------------------------------------

save_panel <- function(
    plot,
    filename,
    width,
    height
) {
  
  ggsave(
    file.path(
      panel_dir,
      paste0(filename, ".pdf")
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
      paste0(filename, ".png")
    ),
    plot,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    bg = "white"
  )
}


centroid_bray_distance <- function(
    control_matrix,
    tempol_matrix
) {
  
  centroids <- rbind(
    Control = colMeans(
      control_matrix
    ),
    Tempol = colMeans(
      tempol_matrix
    )
  )
  
  as.numeric(
    vegdist(
      centroids,
      method = "bray"
    )
  )
}


aggregate_ra_by_cage <- function(
    ra_matrix,
    metadata
) {
  
  cage_ids <- unique(
    metadata$cage_id
  )
  
  output <- do.call(
    rbind,
    lapply(
      cage_ids,
      function(cage_id) {
        
        sample_ids <- metadata$sample_id[
          metadata$cage_id == cage_id
        ]
        
        colMeans(
          ra_matrix[
            sample_ids,
            ,
            drop = FALSE
          ]
        )
      }
    )
  )
  
  rownames(output) <- cage_ids
  
  output
}


# ============================================================
# 4. Input data
# ============================================================

metadata <- result$metadata

family_counts <- as.matrix(
  result$family_counts
)

family_ra <- as.matrix(
  result$family_relative_abundance
)

input_qc <- result$input_qc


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


keep_experimental <-
  metadata$facility %in%
  facility_levels &
  metadata$treatment %in%
  treatment_levels


ae_meta <- metadata[
  keep_experimental,
  ,
  drop = FALSE
]


ae_meta$facility <- factor(
  ae_meta$facility,
  levels = facility_levels
)

ae_meta$treatment <- factor(
  ae_meta$treatment,
  levels = treatment_levels
)


if (nrow(ae_meta) != 180L) {
  stop(
    "Expected 180 experimental mice."
  )
}


cage_sizes <- table(
  ae_meta$cage_id
)

if (
  length(cage_sizes) != 36L ||
  any(cage_sizes != 5L)
) {
  stop(
    "Expected 36 cages with five mice each."
  )
}


# ============================================================
# 5. Use EXACT SAME 29-family filter as final cosine analysis
# ============================================================

keep_family <- cosine_result$family_filter


if (length(keep_family) != ncol(family_counts)) {
  stop(
    "Cosine family filter does not match family table."
  )
}


family_counts_filtered <- family_counts[
  ae_meta$sample_id,
  keep_family,
  drop = FALSE
]


family_ra_filtered <- family_ra[
  ae_meta$sample_id,
  keep_family,
  drop = FALSE
]


family_ra_filtered <- family_ra_filtered /
  rowSums(
    family_ra_filtered
  )


cat("\n")
cat("====================================================\n")
cat("FINAL FIGURE 3 INPUT\n")
cat("====================================================\n")

cat(
  "Mice:",
  nrow(ae_meta),
  "\n"
)

cat(
  "Cages:",
  length(cage_sizes),
  "\n"
)

cat(
  "Families:",
  ncol(family_ra_filtered),
  "\n"
)


# ============================================================
# 6. Cage metadata and cage relative-abundance profiles
# ============================================================

cage_ra <- aggregate_ra_by_cage(
  family_ra_filtered,
  ae_meta
)


cage_ids <- rownames(
  cage_ra
)


cage_meta <- ae_meta[
  match(
    cage_ids,
    ae_meta$cage_id
  ),
  c(
    "cage_id",
    "facility",
    "treatment"
  ),
  drop = FALSE
]


rownames(cage_meta) <- cage_meta$cage_id


# ============================================================
# FIGURE 3A
# Common family-level PCoA
# ============================================================

family_bray <- vegdist(
  family_ra_filtered,
  method = "bray"
)


family_pcoa <- wcmdscale(
  family_bray,
  k = 2,
  eig = TRUE,
  add = "lingoes"
)


positive_eigenvalues <- family_pcoa$eig[
  family_pcoa$eig > 0
]


axis_variance <- 100 *
  family_pcoa$eig[1:2] /
  sum(
    positive_eigenvalues
  )


pcoa_scores <- data.frame(
  sample_id =
    rownames(
      family_pcoa$points
    ),
  PCoA1 =
    family_pcoa$points[, 1],
  PCoA2 =
    family_pcoa$points[, 2],
  stringsAsFactors = FALSE
)


pcoa_scores <- merge(
  pcoa_scores,
  ae_meta[
    ,
    c(
      "sample_id",
      "facility",
      "treatment"
    ),
    drop = FALSE
  ],
  by = "sample_id",
  sort = FALSE
)


pcoa_scores$facility <- factor(
  pcoa_scores$facility,
  levels = facility_levels
)

pcoa_scores$treatment <- factor(
  pcoa_scores$treatment,
  levels = treatment_levels
)


pcoa_centroids <- aggregate(
  cbind(
    PCoA1,
    PCoA2
  ) ~ facility + treatment,
  data = pcoa_scores,
  FUN = mean
)


centroid_control <- subset(
  pcoa_centroids,
  treatment == "Control"
)

centroid_tempol <- subset(
  pcoa_centroids,
  treatment == "Tempol"
)


centroid_arrows <- merge(
  centroid_control,
  centroid_tempol,
  by = "facility",
  suffixes = c(
    "_control",
    "_tempol"
  )
)


figure_3A <- ggplot(
  pcoa_scores,
  aes(
    PCoA1,
    PCoA2,
    colour = facility,
    shape = treatment
  )
) +
  
  geom_point(
    size = 1.7,
    alpha = 0.35,
    stroke = 0.65
  ) +
  
  geom_segment(
    data = centroid_arrows,
    aes(
      x = PCoA1_control,
      y = PCoA2_control,
      xend = PCoA1_tempol,
      yend = PCoA2_tempol,
      colour = facility
    ),
    inherit.aes = FALSE,
    linewidth = 1.25,
    arrow = grid::arrow(
      length = grid::unit(
        0.18,
        "cm"
      ),
      type = "closed"
    )
  ) +
  
  geom_point(
    data = pcoa_centroids,
    aes(
      PCoA1,
      PCoA2,
      colour = facility,
      shape = treatment
    ),
    inherit.aes = FALSE,
    size = 4,
    stroke = 1.15
  ) +
  
  scale_colour_manual(
    values = facility_colors
  ) +
  
  scale_shape_manual(
    values = c(
      Control = 1,
      Tempol = 17
    )
  ) +
  
  labs(
    x = sprintf(
      "PCoA1 (%.1f%%)",
      axis_variance[1]
    ),
    y = sprintf(
      "PCoA2 (%.1f%%)",
      axis_variance[2]
    ),
    colour = "Facility",
    shape = "Treatment"
  ) +
  
  coord_equal() +
  
  base_theme +
  
  theme(
    legend.position = "right"
  )


save_panel(
  figure_3A,
  "Figure_3A_Tempol_PCoA_vectors_FINAL",
  6.2,
  4.7
)


# ============================================================
# FIGURE 3B
# Facility-specific Bray shift
# ============================================================

bootstrap_number <- 5000L


bray_shift_results <- data.frame(
  facility = facility_levels,
  estimate = NA_real_,
  lower.CL = NA_real_,
  upper.CL = NA_real_,
  stringsAsFactors = FALSE
)


set.seed(20260818)


for (i in seq_along(facility_levels)) {
  
  facility_name <- facility_levels[i]
  
  
  control_cages <- cage_meta$cage_id[
    cage_meta$facility == facility_name &
      cage_meta$treatment == "Control"
  ]
  
  
  tempol_cages <- cage_meta$cage_id[
    cage_meta$facility == facility_name &
      cage_meta$treatment == "Tempol"
  ]
  
  
  control_matrix <- cage_ra[
    control_cages,
    ,
    drop = FALSE
  ]
  
  
  tempol_matrix <- cage_ra[
    tempol_cages,
    ,
    drop = FALSE
  ]
  
  
  bray_shift_results$estimate[i] <-
    centroid_bray_distance(
      control_matrix,
      tempol_matrix
    )
  
  
  bootstrap_values <- numeric(
    bootstrap_number
  )
  
  
  for (b in seq_len(bootstrap_number)) {
    
    boot_control <- control_matrix[
      sample(
        seq_len(nrow(control_matrix)),
        size = nrow(control_matrix),
        replace = TRUE
      ),
      ,
      drop = FALSE
    ]
    
    
    boot_tempol <- tempol_matrix[
      sample(
        seq_len(nrow(tempol_matrix)),
        size = nrow(tempol_matrix),
        replace = TRUE
      ),
      ,
      drop = FALSE
    ]
    
    
    bootstrap_values[b] <- centroid_bray_distance(
      boot_control,
      boot_tempol
    )
  }
  
  
  bray_shift_results$lower.CL[i] <- quantile(
    bootstrap_values,
    0.025,
    na.rm = TRUE
  )
  
  
  bray_shift_results$upper.CL[i] <- quantile(
    bootstrap_values,
    0.975,
    na.rm = TRUE
  )
}


bray_shift_results$facility_label <- factor(
  bray_shift_results$facility,
  levels = facility_levels,
  labels = unname(
    facility_labels
  )
)


bray_shift_results$status <- ifelse(
  bray_shift_results$facility == "A",
  "non-SPF",
  "SPF"
)


figure_3B <- ggplot(
  bray_shift_results,
  aes(
    estimate,
    facility_label,
    colour = status
  )
) +
  
  geom_errorbar(
    aes(
      xmin = lower.CL,
      xmax = upper.CL
    ),
    orientation = "y",
    width = 0.16,
    linewidth = 0.9
  ) +
  
  geom_point(
    size = 3.3
  ) +
  
  geom_text(
    aes(
      x = upper.CL + 0.012,
      label = sprintf(
        "%.3f",
        estimate
      )
    ),
    hjust = 0,
    colour = "black",
    size = 3.2,
    fontface = "bold"
  ) +
  
  scale_colour_manual(
    values = status_colors
  ) +
  
  scale_y_discrete(
    limits = rev(
      levels(
        bray_shift_results$facility_label
      )
    )
  ) +
  
  scale_x_continuous(
    limits = c(
      0,
      max(
        bray_shift_results$upper.CL
      ) +
        0.075
    ),
    expand = expansion(
      mult = c(
        0.01,
        0
      )
    )
  ) +
  
  labs(
    x = paste0(
      "Tempol-induced microbiome shift\n",
      "(Bray-Curtis distance)"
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
  figure_3B,
  "Figure_3B_Tempol_Bray_shift_FINAL",
  4.4,
  3.5
)


# ============================================================
# FIGURE 3C
#
# Correct final response-vector cosine matrix
#
# mouse CLR -> cage mean CLR -> facility mean
# ============================================================

cosine_matrix <- cosine_result$cosine_matrix

cosine_summary <- cosine_result$summary


if (
  !identical(
    rownames(cosine_matrix),
    facility_levels
  )
) {
  stop(
    "Unexpected cosine matrix facilities."
  )
}


cosine_data <- expand.grid(
  facility_1 = facility_levels,
  facility_2 = facility_levels,
  stringsAsFactors = FALSE
)


cosine_data$cosine <- mapply(
  function(x, y) {
    cosine_matrix[x, y]
  },
  cosine_data$facility_1,
  cosine_data$facility_2
)


cosine_data$i <- match(
  cosine_data$facility_1,
  facility_levels
)

cosine_data$j <- match(
  cosine_data$facility_2,
  facility_levels
)


cosine_data <- cosine_data[
  cosine_data$i < cosine_data$j,
  ,
  drop = FALSE
]


cosine_data$facility_1 <- factor(
  cosine_data$facility_1,
  levels = facility_levels
)


cosine_data$facility_2 <- factor(
  cosine_data$facility_2,
  levels = rev(
    facility_levels
  )
)


difference_row <- cosine_summary[
  cosine_summary$comparison ==
    "SPF similarity minus A similarity",
  ,
  drop = FALSE
]


if (nrow(difference_row) != 1L) {
  stop(
    "Could not locate final cosine contrast."
  )
}


cosine_caption <- sprintf(
  "A-SPF mean = %.2f; SPF-SPF mean = %.2f; difference = %.2f (95%% CI %.2f-%.2f)",
  cosine_summary$estimate[
    cosine_summary$comparison ==
      "A versus SPF facilities"
  ],
  cosine_summary$estimate[
    cosine_summary$comparison ==
      "Among SPF facilities B-F"
  ],
  difference_row$estimate,
  difference_row$lower_95,
  difference_row$upper_95
)


figure_3C <- ggplot(
  cosine_data,
  aes(
    facility_1,
    facility_2,
    fill = cosine
  )
) +
  
  geom_tile(
    colour = "white",
    linewidth = 1
  ) +
  
  geom_text(
    aes(
      label = sprintf(
        "%.2f",
        cosine
      ),
      colour = cosine >= 0.75
    ),
    fontface = "bold",
    size = 4
  ) +
  
  scale_fill_gradient(
    low = "#F7FBFF",
    high = "#9E0142",
    limits = c(
      0,
      1
    ),
    breaks = seq(
      0,
      1,
      0.25
    ),
    name = "Cosine\nsimilarity"
  ) +
  
  scale_colour_manual(
    values = c(
      `TRUE` = "white",
      `FALSE` = "black"
    ),
    guide = "none"
  ) +
  
  coord_fixed() +
  
  labs(
    x = "Facility",
    y = "Facility",
    caption = cosine_caption
  ) +
  
  base_theme +
  
  theme(
    axis.text = element_text(
      face = "bold"
    ),
    plot.caption = element_text(
      size = 8.5,
      hjust = 0
    )
  )


save_panel(
  figure_3C,
  "Figure_3C_Tempol_vector_similarity_FINAL",
  4.8,
  4.3
)


# ============================================================
# FIGURE 3D
# Cage-level Shannon
# ============================================================

alpha_data <- input_qc[
  input_qc$facility %in%
    facility_levels &
    input_qc$treatment %in%
    treatment_levels,
  ,
  drop = FALSE
]


alpha_data$facility <- factor(
  as.character(
    alpha_data$facility
  ),
  levels = facility_levels
)

alpha_data$treatment <- factor(
  as.character(
    alpha_data$treatment
  ),
  levels = treatment_levels
)

alpha_data$cage_id <- as.character(
  alpha_data$cage_id
)


cage_alpha <- aggregate(
  shannon ~
    cage_id +
    facility +
    treatment,
  data = alpha_data,
  FUN = mean
)


if (nrow(cage_alpha) != 36L) {
  stop(
    "Expected 36 cage Shannon observations."
  )
}


cage_alpha$facility_label <- factor(
  facility_labels[
    as.character(
      cage_alpha$facility
    )
  ],
  levels = unname(
    facility_labels
  )
)


figure_3D <- ggplot(
  cage_alpha,
  aes(
    facility_label,
    shannon,
    colour = treatment
  )
) +
  
  geom_boxplot(
    aes(
      group = interaction(
        facility_label,
        treatment
      )
    ),
    position = position_dodge(
      width = 0.72
    ),
    width = 0.58,
    outlier.shape = NA,
    linewidth = 0.7
  ) +
  
  geom_point(
    position = position_jitterdodge(
      jitter.width = 0.07,
      dodge.width = 0.72
    ),
    size = 2.5
  ) +
  
  scale_colour_manual(
    values = treatment_colors
  ) +
  
  labs(
    x = "Facility",
    y = "Shannon diversity",
    colour = NULL
  ) +
  
  base_theme +
  
  theme(
    legend.position = "top",
    axis.text.x = element_text(
      face = "bold"
    )
  )


save_panel(
  figure_3D,
  "Figure_3D_Shannon_FINAL",
  6.0,
  3.7
)


# ============================================================
# 7. Combined final Figure 3
#
# Original planned layout:
#
# A       B
#
# C       D
# ============================================================

combined_figure <- (
  figure_3A |
    figure_3B
) /
  (
    figure_3C |
      figure_3D
  ) +
  
  plot_layout(
    widths = c(
      1.25,
      1
    ),
    heights = c(
      1.15,
      1
    )
  ) +
  
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.tag = element_text(
        face = "bold",
        size = 16
      )
    )
  )


ggsave(
  file.path(
    figure_root,
    "Figure_3_FINAL_n195.pdf"
  ),
  combined_figure,
  width = 12,
  height = 9,
  units = "in",
  device = grDevices::pdf,
  useDingbats = FALSE,
  bg = "white"
)


ggsave(
  file.path(
    figure_root,
    "Figure_3_FINAL_n195.png"
  ),
  combined_figure,
  width = 12,
  height = 9,
  units = "in",
  dpi = 600,
  bg = "white"
)


# ============================================================
# 8. Save final numerical tables
# ============================================================

write.csv(
  bray_shift_results,
  file.path(
    statistics_dir,
    "Figure_3B_final_Bray_shifts.csv"
  ),
  row.names = FALSE
)


write.csv(
  as.data.frame(
    cosine_matrix
  ),
  file.path(
    statistics_dir,
    "Figure_3C_final_cosine_matrix.csv"
  ),
  row.names = TRUE
)


write.csv(
  cosine_summary,
  file.path(
    statistics_dir,
    "Figure_3C_final_cosine_summary.csv"
  ),
  row.names = FALSE
)


write.csv(
  cage_alpha,
  file.path(
    statistics_dir,
    "Figure_3D_final_cage_Shannon.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 9. Save final Figure 3 object
# ============================================================

saveRDS(
  list(
    family_filter = keep_family,
    pcoa_scores = pcoa_scores,
    pcoa_centroids = pcoa_centroids,
    centroid_arrows = centroid_arrows,
    bray_shift_results = bray_shift_results,
    cosine_matrix = cosine_matrix,
    cosine_summary = cosine_summary,
    cage_alpha = cage_alpha,
    figure_3A = figure_3A,
    figure_3B = figure_3B,
    figure_3C = figure_3C,
    figure_3D = figure_3D,
    combined_figure = combined_figure
  ),
  file.path(
    object_dir,
    "Figure_3_FINAL_n195_results.rds"
  ),
  compress = "xz"
)


# ============================================================
# 10. FINAL SUMMARY
# ============================================================

cat("\n")
cat("====================================================\n")
cat("FINAL FIGURE 3 — n=195\n")
cat("====================================================\n")


cat(
  "Mice:",
  nrow(ae_meta),
  "\n"
)

cat(
  "Cages:",
  length(cage_sizes),
  "\n"
)

cat(
  "Families:",
  ncol(family_ra_filtered),
  "\n"
)


cat("\nBRAY SHIFTS:\n")

print(
  bray_shift_results[
    ,
    c(
      "facility",
      "estimate",
      "lower.CL",
      "upper.CL"
    ),
    drop = FALSE
  ],
  row.names = FALSE,
  digits = 4
)


cat("\nFINAL COSINE MATRIX:\n")

print(
  round(
    cosine_matrix,
    3
  )
)


cat("\nFINAL COSINE CONTRAST:\n")

print(
  cosine_summary,
  row.names = FALSE,
  digits = 5
)


cat(
  "\nFinal Figure saved:\n",
  normalizePath(
    file.path(
      figure_root,
      "Figure_3_FINAL_n195.pdf"
    )
  ),
  "\n",
  sep = ""
)


cat("\n")
cat("====================================================\n")
cat("STEP 8d PASSED — FIGURE 3 FINALIZED\n")
cat("====================================================\n")