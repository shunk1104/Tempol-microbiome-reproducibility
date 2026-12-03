# ============================================================
# Tempol microbiome raw-data pipeline v7
# Step 7: GLOBAL A-F MICROBIOME ANALYSIS
#
# FINAL DATASET:
#   n = 195 total mice
#   A-F experimental mice = 180
#   Original cohort = 15
#
# MICROBIOME EXPERIMENTAL UNIT:
#   cage
#
# PRIMARY:
#   - cage-level Bray-Curtis
#   - cage-level Aitchison
#   - cage-level family CLR contrasts
#   - cage-level Shannon
#
# SUPPORTIVE:
#   - mouse/sample-level analyses
#
# Cage design:
#   5 mice per cage
#   3 Control cages + 3 Tempol cages per facility
#   6 facilities
#   = 36 cages
# ============================================================


# ------------------------------------------------------------
# 0. Packages
# ------------------------------------------------------------

required_packages <- c(
  "ggplot2",
  "vegan",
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
    paste(missing_packages, collapse = ", ")
  )
}

library(ggplot2)
library(vegan)
library(scales)

set.seed(20260818)


# ------------------------------------------------------------
# 1. Paths — public repository
# ------------------------------------------------------------
source(file.path("scripts", "00_config.R"))
assert_file(processed_rds, "Processed n=195 analysis object")
default_rds <- processed_rds
updated_dir <- processed_dir
analysis_data <- readRDS(default_rds)

# ------------------------------------------------------------
# 2. Output directories
# ------------------------------------------------------------

output_dir <- file.path(results_dir, "global_microbiome")

panel_dir <- file.path(
  output_dir,
  "panels"
)

statistics_dir <- file.path(
  output_dir,
  "statistics"
)

object_dir <- file.path(
  output_dir,
  "objects"
)

dir.create(
  panel_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  statistics_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  object_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ------------------------------------------------------------
# 3. Constants
# ------------------------------------------------------------

facility_levels <- LETTERS[1:6]

treatment_levels <- c(
  "Control",
  "Tempol"
)

facility_colors <- c(
  A = "#A23B3B",
  B = "#0072B2",
  C = "#009E73",
  D = "#CC79A7",
  E = "#E69F00",
  F = "#6A51A3",
  O = "#777777"
)

facility_labels <- c(
  O = "Original",
  A = "A (non-SPF)",
  B = "B",
  C = "C",
  D = "D",
  E = "E",
  F = "F"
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
# 4. Helper functions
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
    dpi = dpi,
    bg = "white"
  )
}


write_model_table <- function(
    x,
    filename
) {
  
  out <- as.data.frame(x)
  
  out$term <- rownames(out)
  
  rownames(out) <- NULL
  
  out <- out[
    ,
    c(
      "term",
      setdiff(
        names(out),
        "term"
      )
    ),
    drop = FALSE
  ]
  
  write.csv(
    out,
    file.path(
      statistics_dir,
      filename
    ),
    row.names = FALSE
  )
  
  out
}


clr_transform <- function(
    counts,
    pseudocount = 0.5
) {
  
  log_counts <- log(
    counts + pseudocount
  )
  
  log_counts -
    rowMeans(log_counts)
}


display_family <- function(x) {
  
  x <- gsub(
    "_",
    " ",
    x
  )
  
  tools::toTitleCase(x)
}


fit_A_vs_SPF_contrast <- function(
    clr_matrix,
    metadata
) {
  
  metadata$facility <- factor(
    as.character(metadata$facility),
    levels = facility_levels
  )
  
  design <- model.matrix(
    ~ 0 + facility,
    data = metadata
  )
  
  contrast_vector <- c(
    1,
    rep(-1 / 5, 5)
  )
  
  names(contrast_vector) <- paste0(
    "facility",
    facility_levels
  )
  
  results <- lapply(
    seq_len(ncol(clr_matrix)),
    function(j) {
      
      response <- clr_matrix[, j]
      
      fit <- lm.fit(
        x = design,
        y = response
      )
      
      residual_df <-
        length(response) -
        fit$rank
      
      residual_variance <-
        sum(fit$residuals^2) /
        residual_df
      
      covariance <-
        solve(
          crossprod(design)
        ) *
        residual_variance
      
      estimate <- sum(
        contrast_vector *
          fit$coefficients
      )
      
      standard_error <- sqrt(
        drop(
          t(contrast_vector) %*%
            covariance %*%
            contrast_vector
        )
      )
      
      t_ratio <-
        estimate /
        standard_error
      
      p_value <- 2 *
        pt(
          abs(t_ratio),
          df = residual_df,
          lower.tail = FALSE
        )
      
      critical_value <- qt(
        0.975,
        df = residual_df
      )
      
      data.frame(
        family =
          colnames(clr_matrix)[j],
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
  )
  
  results <- do.call(
    rbind,
    results
  )
  
  results$q_value <- p.adjust(
    results$p_value,
    method = "BH"
  )
  
  results
}


aggregate_profiles_by_cage <- function(
    profile_matrix,
    metadata
) {
  
  if (anyNA(metadata$cage_id)) {
    stop(
      "Missing cage IDs in A-F microbiome metadata."
    )
  }
  
  cage_ids <- unique(
    as.character(metadata$cage_id)
  )
  
  cage_profiles <- do.call(
    rbind,
    lapply(
      cage_ids,
      function(id) {
        
        sample_ids <- metadata$sample_id[
          metadata$cage_id == id
        ]
        
        colMeans(
          profile_matrix[
            sample_ids,
            ,
            drop = FALSE
          ]
        )
      }
    )
  )
  
  rownames(cage_profiles) <- cage_ids
  
  cage_meta <- metadata[
    match(
      cage_ids,
      metadata$cage_id
    ),
    c(
      "facility",
      "treatment"
    ),
    drop = FALSE
  ]
  
  cage_meta$cage_id <- cage_ids
  
  cage_meta$n_mice <- vapply(
    cage_ids,
    function(id) {
      sum(
        metadata$cage_id == id
      )
    },
    integer(1)
  )
  
  rownames(cage_meta) <- cage_meta$cage_id
  
  list(
    profiles = cage_profiles,
    metadata = cage_meta
  )
}


aggregate_counts_by_cage <- function(
    count_matrix,
    metadata
) {
  
  cage_ids <- unique(
    as.character(metadata$cage_id)
  )
  
  cage_counts <- do.call(
    rbind,
    lapply(
      cage_ids,
      function(id) {
        
        sample_ids <- metadata$sample_id[
          metadata$cage_id == id
        ]
        
        colSums(
          count_matrix[
            sample_ids,
            ,
            drop = FALSE
          ]
        )
      }
    )
  )
  
  rownames(cage_counts) <- cage_ids
  
  cage_counts
}


# ============================================================
# 5. Validate input object
# ============================================================

required_elements <- c(
  "sample_metadata",
  "asv_counts",
  "asv_relative_abundance",
  "family_counts",
  "family_relative_abundance"
)

missing_elements <- setdiff(
  required_elements,
  names(analysis_data)
)

if (length(missing_elements) > 0L) {
  stop(
    "analysis_data lacks: ",
    paste(
      missing_elements,
      collapse = ", "
    )
  )
}


metadata <- analysis_data$sample_metadata


if (nrow(metadata) != 195L) {
  stop(
    "Expected n=195 metadata; found ",
    nrow(metadata),
    "."
  )
}


metadata$sample_id <- as.character(
  metadata$sample_id
)

metadata$facility <- factor(
  as.character(metadata$facility),
  levels = c(
    "O",
    facility_levels
  )
)

metadata$treatment <- factor(
  as.character(metadata$treatment),
  levels = c(
    "Original",
    treatment_levels
  )
)


# ------------------------------------------------------------
# Cage ID
# ------------------------------------------------------------

if (!"cage_id" %in% names(metadata)) {
  stop("Processed public analysis object must contain the confirmed `cage_id` field.")
}
metadata$cage_id <- as.character(metadata$cage_id)


# ------------------------------------------------------------
# A-F experimental samples
# ------------------------------------------------------------

treated_metadata_check <- metadata[
  as.character(metadata$facility) %in%
    facility_levels &
    as.character(metadata$treatment) %in%
    treatment_levels,
  ,
  drop = FALSE
]


treated_metadata_check$facility <- factor(
  as.character(
    treated_metadata_check$facility
  ),
  levels = facility_levels
)

treated_metadata_check$treatment <- factor(
  as.character(
    treated_metadata_check$treatment
  ),
  levels = treatment_levels
)


if (nrow(treated_metadata_check) != 180L) {
  stop(
    "Expected 180 A-F Control/Tempol microbiome samples."
  )
}


if (anyNA(treated_metadata_check$cage_id)) {
  stop(
    "Missing cage IDs among A-F microbiome samples."
  )
}


# ------------------------------------------------------------
# 36 cages × 5 mice
# ------------------------------------------------------------

cage_sizes <- table(
  treated_metadata_check$cage_id
)

if (length(cage_sizes) != 36L) {
  stop(
    "Expected exactly 36 A-F microbiome cages; found ",
    length(cage_sizes),
    "."
  )
}

if (any(cage_sizes != 5L)) {
  
  cat("\nCage sizes:\n")
  
  print(cage_sizes)
  
  stop(
    "Expected exactly five microbiome samples per cage."
  )
}


# ------------------------------------------------------------
# 3 cages per Facility x Treatment
# ------------------------------------------------------------

cage_design <- unique(
  treated_metadata_check[
    ,
    c(
      "cage_id",
      "facility",
      "treatment"
    ),
    drop = FALSE
  ]
)


cage_design$facility <- factor(
  as.character(
    cage_design$facility
  ),
  levels = facility_levels
)

cage_design$treatment <- factor(
  as.character(
    cage_design$treatment
  ),
  levels = treatment_levels
)


cages_per_group <- with(
  cage_design,
  table(
    facility,
    treatment
  )
)


cat(
  "\nCages per Facility x Treatment group:\n"
)

print(
  cages_per_group
)


if (
  !all(
    dim(cages_per_group) ==
    c(
      6L,
      2L
    )
  )
) {
  stop(
    "Unexpected Facility x Treatment cage table dimensions."
  )
}


if (
  any(
    cages_per_group != 3L
  )
) {
  stop(
    "Expected exactly three cages per Facility x Treatment group."
  )
}


cat(
  "\nCAGE GROUP DESIGN QC PASSED\n"
)


cat("\n")
cat("====================================================\n")
cat("MICROBIOME CAGE DESIGN QC\n")
cat("====================================================\n")

cat(
  "A-F mice:",
  nrow(treated_metadata_check),
  "\n"
)

cat(
  "A-F cages:",
  length(cage_sizes),
  "\n"
)

cat(
  "Mice per cage:",
  unique(as.integer(cage_sizes)),
  "\n"
)


# ============================================================
# 6. Align abundance matrices
# ============================================================

asv_counts <- as.matrix(
  analysis_data$asv_counts
)

family_counts <- as.matrix(
  analysis_data$family_counts
)

family_ra <- as.matrix(
  analysis_data$family_relative_abundance
)


if (
  !setequal(
    rownames(asv_counts),
    metadata$sample_id
  )
) {
  stop(
    "ASV-count sample IDs do not match metadata."
  )
}


if (
  !setequal(
    rownames(family_counts),
    metadata$sample_id
  )
) {
  stop(
    "Family-count sample IDs do not match metadata."
  )
}


asv_counts <- asv_counts[
  metadata$sample_id,
  ,
  drop = FALSE
]

family_counts <- family_counts[
  metadata$sample_id,
  ,
  drop = FALSE
]

family_ra <- family_ra[
  metadata$sample_id,
  ,
  drop = FALSE
]


library_size <- rowSums(
  asv_counts
)

if (any(library_size <= 0)) {
  stop(
    "At least one sample has zero bacterial reads."
  )
}


asv_ra <- asv_counts /
  library_size


# ============================================================
# 7. Sample-level QC
# ============================================================

input_qc <- data.frame(
  sample_id =
    metadata$sample_id,
  facility =
    as.character(metadata$facility),
  treatment =
    as.character(metadata$treatment),
  cage_id =
    metadata$cage_id,
  bacterial_reads =
    library_size,
  observed_asvs =
    rowSums(
      asv_counts > 0
    ),
  shannon =
    vegan::diversity(
      asv_counts,
      index = "shannon"
    ),
  stringsAsFactors = FALSE
)


write.csv(
  input_qc,
  file.path(
    statistics_dir,
    "sample_level_ASV_QC_n195.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 8. CONTROL MICROBIOME — FIGURE 2A
# ============================================================

control_keep <- as.character(metadata$treatment) %in%
  c(
    "Original",
    "Control"
  )


control_meta <- droplevels(
  metadata[
    control_keep,
    ,
    drop = FALSE
  ]
)


control_ra <- asv_ra[
  control_meta$sample_id,
  ,
  drop = FALSE
]


control_bray <- vegdist(
  control_ra,
  method = "bray"
)


control_pcoa <- wcmdscale(
  control_bray,
  k = 2,
  eig = TRUE,
  add = "lingoes"
)


positive_eigenvalues <-
  control_pcoa$eig[
    control_pcoa$eig > 0
  ]


axis_variance <-
  100 *
  control_pcoa$eig[1:2] /
  sum(positive_eigenvalues)


control_scores <- data.frame(
  sample_id =
    rownames(
      control_pcoa$points
    ),
  PCoA1 =
    control_pcoa$points[, 1],
  PCoA2 =
    control_pcoa$points[, 2],
  stringsAsFactors = FALSE
)


control_scores <- merge(
  control_scores,
  control_meta,
  by = "sample_id",
  sort = FALSE
)


ellipse_data <- subset(
  control_scores,
  facility != "O"
)


figure_2A <- ggplot(
  control_scores,
  aes(
    PCoA1,
    PCoA2,
    colour = facility
  )
) +
  
  stat_ellipse(
    data = ellipse_data,
    aes(
      group = facility
    ),
    type = "norm",
    level = 0.95,
    linewidth = 0.8,
    show.legend = FALSE
  ) +
  
  geom_point(
    size = 2.2,
    alpha = 0.82
  ) +
  
  scale_colour_manual(
    values = facility_colors,
    breaks = c(
      "A",
      "B",
      "C",
      "D",
      "E",
      "F",
      "O"
    ),
    labels = facility_labels[
      c(
        "A",
        "B",
        "C",
        "D",
        "E",
        "F",
        "O"
      )
    ]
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
    colour = NULL
  ) +
  
  coord_equal() +
  
  base_theme +
  
  theme(
    legend.position = "right"
  )


save_panel(
  figure_2A,
  "Figure_2A_control_ASV_PCoA_A_F_n195",
  7.4,
  5.2
)


# ============================================================
# 9. CONTROL FACILITY EFFECT
# ============================================================

af_control_meta <- droplevels(
  subset(
    control_meta,
    facility != "O"
  )
)


af_control_meta$facility <- factor(
  as.character(
    af_control_meta$facility
  ),
  levels = facility_levels
)


af_control_ra <- control_ra[
  af_control_meta$sample_id,
  ,
  drop = FALSE
]


# ------------------------------------------------------------
# Mouse supportive
# ------------------------------------------------------------

af_control_bray <- vegdist(
  af_control_ra,
  method = "bray"
)


set.seed(20260818)

control_mouse_permanova <- adonis2(
  af_control_bray ~ facility,
  data = af_control_meta,
  permutations = 9999
)


control_mouse_dispersion <- betadisper(
  af_control_bray,
  af_control_meta$facility
)


set.seed(20260818)

control_mouse_permdisp <- permutest(
  control_mouse_dispersion,
  permutations = 9999
)


write_model_table(
  control_mouse_permanova,
  "PERMANOVA_control_facility_mouse_supportive_Bray.csv"
)


capture.output(
  control_mouse_permdisp,
  file = file.path(
    statistics_dir,
    "PERMDISP_control_facility_mouse_supportive_Bray.txt"
  )
)


# ------------------------------------------------------------
# Cage PRIMARY
# ------------------------------------------------------------

control_cage_data <- aggregate_profiles_by_cage(
  af_control_ra,
  af_control_meta
)


control_cage_meta <-
  control_cage_data$metadata


control_cage_meta$facility <- factor(
  as.character(
    control_cage_meta$facility
  ),
  levels = facility_levels
)


control_cage_bray <- vegdist(
  control_cage_data$profiles,
  method = "bray"
)


set.seed(20260818)

control_cage_permanova <- adonis2(
  control_cage_bray ~ facility,
  data = control_cage_meta,
  permutations = 9999
)


control_cage_dispersion <- betadisper(
  control_cage_bray,
  control_cage_meta$facility
)


set.seed(20260818)

control_cage_permdisp <- permutest(
  control_cage_dispersion,
  permutations = 9999
)


write_model_table(
  control_cage_permanova,
  "PERMANOVA_control_facility_CAGE_PRIMARY_Bray.csv"
)


capture.output(
  control_cage_permdisp,
  file = file.path(
    statistics_dir,
    "PERMDISP_control_facility_CAGE_PRIMARY_Bray.txt"
  )
)


# ============================================================
# 10. CONTROL A vs B-F — Bray-Curtis
# ============================================================

af_control_meta$spf_status <- factor(
  ifelse(
    af_control_meta$facility == "A",
    "A_non_SPF",
    "B_F_SPF"
  )
)


set.seed(20260818)

control_A_vs_SPF_mouse_permanova <- adonis2(
  af_control_bray ~ spf_status,
  data = af_control_meta,
  permutations = 9999
)


write_model_table(
  control_A_vs_SPF_mouse_permanova,
  "PERMANOVA_control_A_vs_B_F_mouse_supportive_Bray.csv"
)


control_cage_meta$spf_status <- factor(
  ifelse(
    control_cage_meta$facility == "A",
    "A_non_SPF",
    "B_F_SPF"
  )
)


set.seed(20260818)

control_A_vs_SPF_cage_permanova <- adonis2(
  control_cage_bray ~ spf_status,
  data = control_cage_meta,
  permutations = 9999
)


write_model_table(
  control_A_vs_SPF_cage_permanova,
  "PERMANOVA_control_A_vs_B_F_CAGE_PRIMARY_Bray.csv"
)


# ============================================================
# 11. FIGURE 2B — CONTROL FAMILY COMPOSITION
# ============================================================

control_family_ra <- family_ra[
  control_meta$sample_id,
  ,
  drop = FALSE
]


control_family_ra <- control_family_ra /
  rowSums(control_family_ra)


mean_family <- colMeans(
  control_family_ra
)


top_families <- names(
  sort(
    mean_family,
    decreasing = TRUE
  )
)[
  seq_len(
    min(
      10L,
      length(mean_family)
    )
  )
]


composition_list <- vector(
  "list",
  nrow(control_family_ra)
)


for (i in seq_len(nrow(control_family_ra))) {
  
  values <- control_family_ra[
    i,
    top_families
  ]
  
  composition_list[[i]] <- data.frame(
    sample_id =
      rownames(control_family_ra)[i],
    family =
      c(
        top_families,
        "Other"
      ),
    abundance =
      c(
        values,
        max(
          0,
          1 - sum(values)
        )
      ),
    stringsAsFactors = FALSE
  )
}


composition_long <- do.call(
  rbind,
  composition_list
)


composition_long <- merge(
  composition_long,
  control_meta[
    ,
    c(
      "sample_id",
      "facility"
    ),
    drop = FALSE
  ],
  by = "sample_id",
  sort = FALSE
)


composition_summary <- aggregate(
  abundance ~ facility + family,
  data = composition_long,
  FUN = mean
)


composition_summary$facility_label <- factor(
  facility_labels[
    as.character(
      composition_summary$facility
    )
  ],
  levels = unname(
    facility_labels
  )
)


family_order <- c(
  rev(top_families),
  "Other"
)


composition_summary$family <- factor(
  composition_summary$family,
  levels = family_order
)


composition_palette <- c(
  setNames(
    hcl.colors(
      length(top_families),
      palette = "Spectral",
      rev = TRUE
    ),
    top_families
  ),
  Other = "#B3B3B3"
)


composition_labels <- setNames(
  display_family(
    names(composition_palette)
  ),
  names(composition_palette)
)


figure_2B <- ggplot(
  composition_summary,
  aes(
    facility_label,
    abundance,
    fill = family
  )
) +
  
  geom_col(
    width = 0.75,
    colour = "white",
    linewidth = 0.25
  ) +
  
  scale_fill_manual(
    values =
      composition_palette,
    breaks =
      rev(family_order),
    labels =
      composition_labels[
        rev(family_order)
      ]
  ) +
  
  scale_y_continuous(
    labels =
      percent_format(
        accuracy = 1
      ),
    breaks =
      seq(
        0,
        1,
        0.25
      ),
    expand =
      c(
        0,
        0
      )
  ) +
  
  # Use a coordinate window rather than scale limits. This keeps
  # numerically valid stacked bars even when floating-point summation
  # makes a stack infinitesimally greater than 1.0.
  coord_cartesian(
    ylim = c(0, 1),
    expand = FALSE
  ) +
  
  labs(
    x = NULL,
    y = "Mean relative abundance",
    fill = "Family"
  ) +
  
  base_theme +
  
  theme(
    axis.text.x =
      element_text(
        face = "bold"
      ),
    legend.text =
      element_text(
        face = "italic"
      )
  )


save_panel(
  figure_2B,
  "Figure_2B_control_family_composition_A_F_n195",
  8.2,
  4.8
)


write.csv(
  composition_summary,
  file.path(
    statistics_dir,
    "control_family_composition_A_F_n195.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 12. FIGURE 2C
#
# Families distinguishing non-SPF Facility A
#
# CAGE LEVEL = PRIMARY
# MOUSE LEVEL = SUPPORTIVE
# ============================================================

control_family_counts_AF <- family_counts[
  af_control_meta$sample_id,
  ,
  drop = FALSE
]


control_family_ra_AF <-
  control_family_counts_AF /
  rowSums(control_family_counts_AF)


family_prevalence <- colMeans(
  control_family_counts_AF > 0
)


family_mean_percent <-
  100 *
  colMeans(control_family_ra_AF)


family_total_reads <- colSums(
  control_family_counts_AF
)


family_test_keep <-
  family_prevalence >= 0.10 &
  family_total_reads >= 10


if (sum(family_test_keep) < 2L) {
  stop(
    "Fewer than two families passed Figure 2C filter."
  )
}


# ------------------------------------------------------------
# Mouse supportive
# ------------------------------------------------------------

control_family_clr <- clr_transform(
  control_family_counts_AF[
    ,
    family_test_keep,
    drop = FALSE
  ],
  pseudocount = 0.5
)


family_A_vs_SPF_mouse <- fit_A_vs_SPF_contrast(
  control_family_clr,
  af_control_meta
)


family_A_vs_SPF_mouse$mean_percent <-
  family_mean_percent[
    family_A_vs_SPF_mouse$family
  ]


family_A_vs_SPF_mouse$prevalence_percent <-
  100 *
  family_prevalence[
    family_A_vs_SPF_mouse$family
  ]


family_A_vs_SPF_mouse$total_reads <-
  family_total_reads[
    family_A_vs_SPF_mouse$family
  ]


# ------------------------------------------------------------
# Cage PRIMARY
# ------------------------------------------------------------

control_family_cage_counts <- aggregate_counts_by_cage(
  control_family_counts_AF,
  af_control_meta
)


control_family_cage_meta <- af_control_meta[
  match(
    rownames(control_family_cage_counts),
    af_control_meta$cage_id
  ),
  c(
    "facility"
  ),
  drop = FALSE
]


control_family_cage_meta$cage_id <-
  rownames(control_family_cage_counts)


rownames(control_family_cage_meta) <-
  control_family_cage_meta$cage_id


control_family_cage_meta$facility <- factor(
  as.character(
    control_family_cage_meta$facility
  ),
  levels = facility_levels
)


control_family_cage_clr <- clr_transform(
  control_family_cage_counts[
    ,
    family_test_keep,
    drop = FALSE
  ],
  pseudocount = 0.5
)


family_A_vs_SPF_cage <- fit_A_vs_SPF_contrast(
  control_family_cage_clr,
  control_family_cage_meta
)


cage_stat_columns <- setdiff(
  names(family_A_vs_SPF_cage),
  "family"
)


names(family_A_vs_SPF_cage)[
  match(
    cage_stat_columns,
    names(family_A_vs_SPF_cage)
  )
] <- paste0(
  cage_stat_columns,
  "_cage"
)


family_A_vs_SPF <- merge(
  family_A_vs_SPF_mouse,
  family_A_vs_SPF_cage,
  by = "family",
  all.x = TRUE,
  sort = FALSE
)


family_A_vs_SPF$direction_concordant <- with(
  family_A_vs_SPF,
  sign(estimate) ==
    sign(estimate_cage)
)


family_A_vs_SPF <- family_A_vs_SPF[
  order(
    family_A_vs_SPF$q_value_cage,
    -abs(
      family_A_vs_SPF$estimate_cage
    )
  ),
  ,
  drop = FALSE
]


write.csv(
  family_A_vs_SPF,
  file.path(
    statistics_dir,
    "Figure_2C_family_A_vs_mean_B_F_complete_results_n195.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# Display primary significant families
# ------------------------------------------------------------

display_candidates <- subset(
  family_A_vs_SPF,
  q_value_cage < 0.05 &
    mean_percent >= 0.01 &
    prevalence_percent >= 10 &
    direction_concordant
)


if (nrow(display_candidates) == 0L) {
  
  warning(
    paste(
      "No family met all primary Figure 2C criteria;",
      "showing the 12 lowest cage-level FDR families."
    )
  )
  
  display_candidates <- family_A_vs_SPF
}


display_candidates <- head(
  display_candidates[
    order(
      -abs(
        display_candidates$estimate_cage
      )
    ),
    ,
    drop = FALSE
  ],
  12
)


display_candidates$direction <- ifelse(
  display_candidates$estimate_cage > 0,
  "Enriched in A",
  "Depleted in A"
)


display_candidates$family_label <- display_family(
  display_candidates$family
)


display_candidates$family_label <- factor(
  display_candidates$family_label,
  levels = rev(
    display_candidates$family_label[
      order(
        display_candidates$estimate_cage,
        decreasing = TRUE
      )
    ]
  )
)


display_candidates$value_label <- sprintf(
  "%+.2f",
  display_candidates$estimate_cage
)


label_padding <- 0.05 *
  diff(
    range(
      c(
        display_candidates$lower_CL_cage,
        display_candidates$upper_CL_cage
      )
    )
  )


if (
  !is.finite(label_padding) ||
  label_padding == 0
) {
  label_padding <- 0.1
}


display_candidates$label_x <- ifelse(
  display_candidates$estimate_cage > 0,
  display_candidates$upper_CL_cage +
    label_padding,
  display_candidates$lower_CL_cage -
    label_padding
)


display_candidates$label_hjust <- ifelse(
  display_candidates$estimate_cage > 0,
  0,
  1
)


figure_2C <- ggplot(
  display_candidates,
  aes(
    estimate_cage,
    family_label,
    colour = direction
  )
) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.6
  ) +
  
  geom_errorbar(
    aes(
      xmin = lower_CL_cage,
      xmax = upper_CL_cage
    ),
    width = 0.16,
    linewidth = 0.8,
    orientation = "y"
  ) +
  
  geom_point(
    size = 3
  ) +
  
  geom_text(
    aes(
      x = label_x,
      label = value_label,
      hjust = label_hjust
    ),
    colour = "black",
    fontface = "bold",
    size = 3.2
  ) +
  
  scale_colour_manual(
    values = c(
      "Depleted in A" = "#0072B2",
      "Enriched in A" = "#A23B3B"
    )
  ) +
  
  scale_x_continuous(
    expand = expansion(
      mult = c(
        0.18,
        0.18
      )
    )
  ) +
  
  labs(
    x = paste0(
      "Cage-level CLR difference\n",
      "A - mean(B, C, D, E, F)"
    ),
    y = NULL,
    colour = NULL
  ) +
  
  base_theme +
  
  theme(
    legend.position = "top",
    panel.grid.major.y =
      element_blank()
  )


save_panel(
  figure_2C,
  "Figure_2C_A_distinctive_families_CAGE_PRIMARY_n195",
  7.2,
  5.5
)


write.csv(
  display_candidates,
  file.path(
    statistics_dir,
    "Figure_2C_displayed_families_n195.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 13. GLOBAL FACILITY x TREATMENT — BRAY-CURTIS
# ============================================================

treated_meta <- droplevels(
  subset(
    metadata,
    as.character(facility) %in%
      facility_levels &
      as.character(treatment) %in%
      treatment_levels
  )
)


treated_meta$facility <- factor(
  as.character(
    treated_meta$facility
  ),
  levels = facility_levels
)


treated_meta$treatment <- factor(
  as.character(
    treated_meta$treatment
  ),
  levels = treatment_levels
)


treated_ra <- asv_ra[
  treated_meta$sample_id,
  ,
  drop = FALSE
]


# ------------------------------------------------------------
# Mouse SUPPORTIVE
# ------------------------------------------------------------

treated_bray <- vegdist(
  treated_ra,
  method = "bray"
)


set.seed(20260818)

global_mouse_permanova <- adonis2(
  treated_bray ~
    facility *
    treatment,
  data = treated_meta,
  permutations = 9999,
  by = "terms"
)


treated_meta$facility_treatment <- interaction(
  treated_meta$facility,
  treated_meta$treatment,
  drop = TRUE
)


global_mouse_dispersion <- betadisper(
  treated_bray,
  treated_meta$facility_treatment
)


set.seed(20260818)

global_mouse_permdisp <- permutest(
  global_mouse_dispersion,
  permutations = 9999
)


write_model_table(
  global_mouse_permanova,
  "PERMANOVA_mouse_supportive_facility_treatment_Bray.csv"
)


capture.output(
  global_mouse_permdisp,
  file = file.path(
    statistics_dir,
    "PERMDISP_mouse_supportive_facility_treatment_Bray.txt"
  )
)


# ------------------------------------------------------------
# Cage PRIMARY
# ------------------------------------------------------------

cage_bray_data <- aggregate_profiles_by_cage(
  treated_ra,
  treated_meta
)


cage_bray_data$metadata$facility <- factor(
  as.character(
    cage_bray_data$metadata$facility
  ),
  levels = facility_levels
)


cage_bray_data$metadata$treatment <- factor(
  as.character(
    cage_bray_data$metadata$treatment
  ),
  levels = treatment_levels
)


cage_bray <- vegdist(
  cage_bray_data$profiles,
  method = "bray"
)


set.seed(20260818)

global_cage_permanova <- adonis2(
  cage_bray ~
    facility *
    treatment,
  data = cage_bray_data$metadata,
  permutations = 9999,
  by = "terms"
)


cage_bray_data$metadata$facility_treatment <- interaction(
  cage_bray_data$metadata$facility,
  cage_bray_data$metadata$treatment,
  drop = TRUE
)


global_cage_dispersion <- betadisper(
  cage_bray,
  cage_bray_data$metadata$facility_treatment
)


set.seed(20260818)

global_cage_permdisp <- permutest(
  global_cage_dispersion,
  permutations = 9999
)


write_model_table(
  global_cage_permanova,
  "PERMANOVA_CAGE_PRIMARY_facility_treatment_Bray.csv"
)


capture.output(
  global_cage_permdisp,
  file = file.path(
    statistics_dir,
    "PERMDISP_CAGE_PRIMARY_facility_treatment_Bray.txt"
  )
)


write.csv(
  cage_bray_data$metadata,
  file.path(
    statistics_dir,
    "cage_aggregation_sample_counts_n195.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 14. AITCHISON
# ============================================================

asv_prevalence <- colMeans(
  asv_counts[
    treated_meta$sample_id,
    ,
    drop = FALSE
  ] > 0
)


aitchison_keep <-
  asv_prevalence >= 0.10


if (sum(aitchison_keep) < 2L) {
  stop(
    "Fewer than two ASVs passed Aitchison prevalence filter."
  )
}


# ------------------------------------------------------------
# Mouse supportive
# ------------------------------------------------------------

treated_clr <- clr_transform(
  asv_counts[
    treated_meta$sample_id,
    aitchison_keep,
    drop = FALSE
  ],
  pseudocount = 0.5
)


treated_aitchison <- dist(
  treated_clr,
  method = "euclidean"
)


set.seed(20260818)

global_mouse_aitchison_permanova <- adonis2(
  treated_aitchison ~
    facility *
    treatment,
  data = treated_meta,
  permutations = 9999,
  by = "terms"
)


global_mouse_aitchison_dispersion <- betadisper(
  treated_aitchison,
  treated_meta$facility_treatment
)


set.seed(20260818)

global_mouse_aitchison_permdisp <- permutest(
  global_mouse_aitchison_dispersion,
  permutations = 9999
)


write_model_table(
  global_mouse_aitchison_permanova,
  "PERMANOVA_mouse_supportive_facility_treatment_Aitchison.csv"
)


capture.output(
  global_mouse_aitchison_permdisp,
  file = file.path(
    statistics_dir,
    "PERMDISP_mouse_supportive_facility_treatment_Aitchison.txt"
  )
)


# ------------------------------------------------------------
# Cage PRIMARY
# ------------------------------------------------------------

treated_cage_counts <- aggregate_counts_by_cage(
  asv_counts[
    treated_meta$sample_id,
    ,
    drop = FALSE
  ],
  treated_meta
)


cage_aitchison_prevalence <- colMeans(
  treated_cage_counts > 0
)


cage_aitchison_keep <-
  cage_aitchison_prevalence >= 0.10


if (sum(cage_aitchison_keep) < 2L) {
  stop(
    "Fewer than two ASVs passed cage-level Aitchison filter."
  )
}


treated_cage_clr <- clr_transform(
  treated_cage_counts[
    ,
    cage_aitchison_keep,
    drop = FALSE
  ],
  pseudocount = 0.5
)


treated_cage_aitchison <- dist(
  treated_cage_clr,
  method = "euclidean"
)


set.seed(20260818)

global_cage_aitchison_permanova <- adonis2(
  treated_cage_aitchison ~
    facility *
    treatment,
  data = cage_bray_data$metadata,
  permutations = 9999,
  by = "terms"
)


global_cage_aitchison_dispersion <- betadisper(
  treated_cage_aitchison,
  cage_bray_data$metadata$facility_treatment
)


set.seed(20260818)

global_cage_aitchison_permdisp <- permutest(
  global_cage_aitchison_dispersion,
  permutations = 9999
)


write_model_table(
  global_cage_aitchison_permanova,
  "PERMANOVA_CAGE_PRIMARY_facility_treatment_Aitchison.csv"
)


capture.output(
  global_cage_aitchison_permdisp,
  file = file.path(
    statistics_dir,
    "PERMDISP_CAGE_PRIMARY_facility_treatment_Aitchison.txt"
  )
)


# ============================================================
# 15. SHANNON DIVERSITY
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
  alpha_data$facility,
  levels = facility_levels
)


alpha_data$treatment <- factor(
  alpha_data$treatment,
  levels = treatment_levels
)


# ------------------------------------------------------------
# Mouse supportive
# ------------------------------------------------------------

alpha_mouse_model <- lm(
  shannon ~
    facility *
    treatment,
  data = alpha_data
)


alpha_mouse_anova <- anova(
  alpha_mouse_model
)


write_model_table(
  alpha_mouse_anova,
  "ANOVA_Shannon_mouse_supportive_facility_treatment.csv"
)


# ------------------------------------------------------------
# Cage PRIMARY
# ------------------------------------------------------------

cage_alpha <- aggregate(
  shannon ~
    cage_id +
    facility +
    treatment,
  data = alpha_data,
  FUN = mean
)


cage_alpha$facility <- factor(
  cage_alpha$facility,
  levels = facility_levels
)


cage_alpha$treatment <- factor(
  cage_alpha$treatment,
  levels = treatment_levels
)


if (nrow(cage_alpha) != 36L) {
  stop(
    "Expected 36 cage-level Shannon values."
  )
}


alpha_cage_model <- lm(
  shannon ~
    facility *
    treatment,
  data = cage_alpha
)


alpha_cage_anova <- anova(
  alpha_cage_model
)


write_model_table(
  alpha_cage_anova,
  "ANOVA_Shannon_CAGE_PRIMARY_facility_treatment.csv"
)


# ============================================================
# 16. SAVE REUSABLE OBJECT
# ============================================================

saveRDS(
  list(
    source_analysis_object =
      normalizePath(default_rds),
    
    metadata =
      metadata,
    
    asv_counts =
      asv_counts,
    
    asv_relative_abundance =
      asv_ra,
    
    family_counts =
      family_counts,
    
    family_relative_abundance =
      family_ra,
    
    input_qc =
      input_qc,
    
    control_bray =
      control_bray,
    
    control_pcoa =
      control_pcoa,
    
    control_scores =
      control_scores,
    
    control_cage_bray =
      control_cage_bray,
    
    control_cage_data =
      control_cage_data,
    
    control_mouse_permanova =
      control_mouse_permanova,
    
    control_cage_permanova =
      control_cage_permanova,
    
    control_A_vs_SPF_mouse_permanova =
      control_A_vs_SPF_mouse_permanova,
    
    control_A_vs_SPF_cage_permanova =
      control_A_vs_SPF_cage_permanova,
    
    family_A_vs_SPF =
      family_A_vs_SPF,
    
    family_A_vs_SPF_mouse =
      family_A_vs_SPF_mouse,
    
    family_A_vs_SPF_cage =
      family_A_vs_SPF_cage,
    
    treated_bray =
      treated_bray,
    
    cage_bray =
      cage_bray,
    
    cage_bray_data =
      cage_bray_data,
    
    global_mouse_permanova =
      global_mouse_permanova,
    
    global_cage_permanova =
      global_cage_permanova,
    
    global_mouse_aitchison_permanova =
      global_mouse_aitchison_permanova,
    
    global_cage_aitchison_permanova =
      global_cage_aitchison_permanova,
    
    global_mouse_aitchison_permdisp =
      global_mouse_aitchison_permdisp,
    
    global_cage_aitchison_permdisp =
      global_cage_aitchison_permdisp,
    
    alpha_mouse_model =
      alpha_mouse_model,
    
    alpha_cage_model =
      alpha_cage_model,
    
    alpha_mouse_anova =
      alpha_mouse_anova,
    
    alpha_cage_anova =
      alpha_cage_anova,
    
    figure_2A =
      figure_2A,
    
    figure_2B =
      figure_2B,
    
    figure_2C =
      figure_2C
  ),
  
  file.path(
    object_dir,
    "global_microbiome_A_F_n195_results.rds"
  ),
  
  compress = "xz"
)


# ============================================================
# 17. FULL REPORT
# ============================================================

capture.output(
  list(
    
    sessionInfo =
      sessionInfo(),
    
    dataset =
      list(
        samples = nrow(metadata),
        primary_bacterial_ASVs = ncol(asv_counts),
        A_F_mice = nrow(treated_meta),
        cages = nrow(cage_bray_data$metadata),
        mice_per_cage = cage_sizes
      ),
    
    control_facility_CAGE_PRIMARY_PERMANOVA =
      control_cage_permanova,
    
    control_facility_CAGE_PRIMARY_PERMDISP =
      control_cage_permdisp,
    
    control_facility_mouse_supportive_PERMANOVA =
      control_mouse_permanova,
    
    control_A_vs_BF_CAGE_PRIMARY_PERMANOVA =
      control_A_vs_SPF_cage_permanova,
    
    Figure_2C_family_results =
      family_A_vs_SPF,
    
    global_CAGE_PRIMARY_Bray_PERMANOVA =
      global_cage_permanova,
    
    global_CAGE_PRIMARY_Bray_PERMDISP =
      global_cage_permdisp,
    
    global_mouse_supportive_Bray_PERMANOVA =
      global_mouse_permanova,
    
    global_CAGE_PRIMARY_Aitchison_PERMANOVA =
      global_cage_aitchison_permanova,
    
    global_CAGE_PRIMARY_Aitchison_PERMDISP =
      global_cage_aitchison_permdisp,
    
    global_mouse_supportive_Aitchison_PERMANOVA =
      global_mouse_aitchison_permanova,
    
    Shannon_CAGE_PRIMARY =
      alpha_cage_anova,
    
    Shannon_mouse_supportive =
      alpha_mouse_anova
  ),
  
  file = file.path(
    statistics_dir,
    "global_microbiome_A_F_n195_full_report.txt"
  )
)


# ============================================================
# 18. FINAL SUMMARY
# ============================================================

cat("\n")
cat("====================================================\n")
cat("STEP 7 — GLOBAL A-F MICROBIOME — FINAL n=195\n")
cat("====================================================\n")


cat(
  "Samples:",
  nrow(metadata),
  "\n"
)


cat(
  "Primary bacterial ASVs:",
  ncol(asv_counts),
  "\n"
)


cat(
  "A-F experimental mice:",
  nrow(treated_meta),
  "\n"
)


cat(
  "Cages:",
  nrow(cage_bray_data$metadata),
  "\n"
)


cat(
  "Mice per cage:",
  unique(
    cage_bray_data$metadata$n_mice
  ),
  "\n"
)


cat(
  "ASVs retained for mouse-level Aitchison:",
  sum(aitchison_keep),
  "\n"
)


cat(
  "ASVs retained for cage-level Aitchison:",
  sum(cage_aitchison_keep),
  "\n"
)


cat("\n")
cat("----------------------------------------------------\n")
cat("CONTROL FACILITY EFFECT — CAGE PRIMARY\n")
cat("----------------------------------------------------\n")

print(
  control_cage_permanova
)


cat("\nControl cage PERMDISP:\n")

print(
  control_cage_permdisp
)


cat("\n")
cat("----------------------------------------------------\n")
cat("CONTROL A vs B-F — CAGE PRIMARY\n")
cat("----------------------------------------------------\n")

print(
  control_A_vs_SPF_cage_permanova
)


cat("\n")
cat("----------------------------------------------------\n")
cat("FIGURE 2C\n")
cat("----------------------------------------------------\n")


cat(
  "Tested families:",
  nrow(family_A_vs_SPF),
  "\n"
)


cat(
  "Cage-level FDR-significant families:",
  sum(
    family_A_vs_SPF$q_value_cage < 0.05,
    na.rm = TRUE
  ),
  "\n"
)


cat(
  "Supportive mouse-level FDR-significant families:",
  sum(
    family_A_vs_SPF$q_value < 0.05,
    na.rm = TRUE
  ),
  "\n"
)


cat(
  "Displayed families:",
  nrow(display_candidates),
  "\n"
)


print(
  display_candidates[
    ,
    c(
      "family",
      "estimate_cage",
      "lower_CL_cage",
      "upper_CL_cage",
      "q_value_cage",
      "mean_percent",
      "prevalence_percent",
      "estimate",
      "q_value",
      "direction_concordant"
    ),
    drop = FALSE
  ],
  row.names = FALSE,
  digits = 4
)


cat("\n")
cat("----------------------------------------------------\n")
cat("GLOBAL FACILITY x TREATMENT — BRAY — CAGE PRIMARY\n")
cat("----------------------------------------------------\n")

print(
  global_cage_permanova
)


cat("\nCage-level Bray PERMDISP:\n")

print(
  global_cage_permdisp
)


cat("\n")
cat("----------------------------------------------------\n")
cat("GLOBAL FACILITY x TREATMENT — AITCHISON — CAGE PRIMARY\n")
cat("----------------------------------------------------\n")

print(
  global_cage_aitchison_permanova
)


cat("\nCage-level Aitchison PERMDISP:\n")

print(
  global_cage_aitchison_permdisp
)


cat("\n")
cat("----------------------------------------------------\n")
cat("SHANNON — CAGE PRIMARY\n")
cat("----------------------------------------------------\n")

print(
  alpha_cage_anova
)


cat("\n")
cat("----------------------------------------------------\n")
cat("SUPPORTIVE MOUSE-LEVEL BRAY\n")
cat("----------------------------------------------------\n")

print(
  global_mouse_permanova
)


cat("\n")
cat("----------------------------------------------------\n")
cat("SUPPORTIVE MOUSE-LEVEL AITCHISON\n")
cat("----------------------------------------------------\n")

print(
  global_mouse_aitchison_permanova
)


cat("\n")
cat("----------------------------------------------------\n")
cat("SUPPORTIVE MOUSE-LEVEL SHANNON\n")
cat("----------------------------------------------------\n")

print(
  alpha_mouse_anova
)


cat(
  "\nPanels saved in:\n",
  normalizePath(panel_dir),
  "\n",
  sep = ""
)


cat(
  "Statistics saved in:\n",
  normalizePath(statistics_dir),
  "\n",
  sep = ""
)


cat(
  "Objects saved in:\n",
  normalizePath(object_dir),
  "\n",
  sep = ""
)


cat("\n")
cat("====================================================\n")
cat("STEP 7 PASSED — FINAL n=195 MICROBIOME ANALYSIS CREATED\n")
cat("====================================================\n")