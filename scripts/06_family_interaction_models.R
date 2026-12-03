# ============================================================
# Tempol microbiome pipeline v7
# Step 9: Figure 4 — MIXED-MODEL PRIMARY ANALYSIS
#
# FINAL DATASET:
#   n = 195 total
#   A-F experimental mice = 180
#   36 cages
#   5 mice/cage
#
# PRIMARY FAMILY MODEL:
#
#   mouse-level CLR ~ facility * treatment + (1 | cage_id)
#
# This retains all mouse-level microbiome observations while
# accounting for within-cage dependence.
#
# PRIMARY:
#   Linear mixed model with cage random intercept
#
# SENSITIVITY:
#   Cage-mean CLR linear model
#
# SUPPORTIVE ONLY:
#   Naive mouse-level linear model without cage term
#
# Figure 4A:
#   Heatmap of facility-specific Tempol effects
#
# Figure 4B:
#   Mixed-model Facility x Treatment F statistics
#
# Figure 4C:
#   Representative FDR-significant families
#   displayed as individual mice + cage means
# ============================================================


# ------------------------------------------------------------
# 0. Packages
# ------------------------------------------------------------

required_packages <- c(
  "ggplot2",
  "lme4",
  "lmerTest",
  "emmeans",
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
    paste(
      missing_packages,
      collapse = ", "
    )
  )
}


library(ggplot2)
library(lme4)
library(lmerTest)
library(emmeans)
library(scales)
library(patchwork)

set.seed(20260818)


# ------------------------------------------------------------
# 1. Paths — public repository
# ------------------------------------------------------------
source(file.path("scripts", "00_config.R"))
global_root <- file.path(results_dir, "global_microbiome")
step7_rds <- file.path(global_root, "objects", "global_microbiome_A_F_n195_results.rds")
assert_file(step7_rds, "Global microbiome results object")
result <- readRDS(step7_rds)
figure_root <- file.path(results_dir, "family_interaction")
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
    strip.background = element_blank(),
    strip.text = element_text(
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
# Extract Type III Facility x Treatment row
# ------------------------------------------------------------

extract_mixed_interaction <- function(
    model
) {
  
  anova_table <- anova(
    model,
    type = 3,
    ddf = "Satterthwaite"
  )
  
  
  interaction_row <- anova_table[
    "facility:treatment",
    ,
    drop = FALSE
  ]
  
  
  data.frame(
    interaction_F =
      interaction_row$`F value`,
    numerator_df =
      interaction_row$NumDF,
    denominator_df =
      interaction_row$DenDF,
    p_value =
      interaction_row$`Pr(>F)`,
    stringsAsFactors = FALSE
  )
}


# ------------------------------------------------------------
# Cage-mean sensitivity interaction
# ------------------------------------------------------------

extract_cage_mean_interaction <- function(
    response,
    metadata
) {
  
  model_data <- data.frame(
    y = response,
    facility = metadata$facility,
    treatment = metadata$treatment
  )
  
  
  model_data$facility <- factor(
    model_data$facility,
    levels = facility_levels
  )
  
  model_data$treatment <- factor(
    model_data$treatment,
    levels = treatment_levels
  )
  
  
  contrasts(
    model_data$facility
  ) <- contr.sum(
    length(
      facility_levels
    )
  )
  
  
  contrasts(
    model_data$treatment
  ) <- contr.sum(
    length(
      treatment_levels
    )
  )
  
  
  full_model <- lm(
    y ~ facility * treatment,
    data = model_data
  )
  
  
  anova_result <- drop1(
    full_model,
    scope = ~ facility:treatment,
    test = "F"
  )
  
  
  interaction_row <- anova_result[
    "facility:treatment",
    ,
    drop = FALSE
  ]
  
  
  data.frame(
    sensitivity_F =
      interaction_row$`F value`,
    sensitivity_df =
      interaction_row$Df,
    sensitivity_p =
      interaction_row$`Pr(>F)`,
    stringsAsFactors = FALSE
  )
}


# ------------------------------------------------------------
# Naive mouse-level supportive interaction
# ------------------------------------------------------------

extract_naive_mouse_interaction <- function(
    response,
    metadata
) {
  
  model_data <- data.frame(
    y = response,
    facility = metadata$facility,
    treatment = metadata$treatment
  )
  
  
  full_model <- lm(
    y ~ facility * treatment,
    data = model_data
  )
  
  
  reduced_model <- lm(
    y ~ facility + treatment,
    data = model_data
  )
  
  
  comparison <- anova(
    reduced_model,
    full_model
  )
  
  
  data.frame(
    naive_F =
      comparison$F[2],
    naive_p =
      comparison$`Pr(>F)`[2],
    stringsAsFactors = FALSE
  )
}


# ============================================================
# 4. Load data
# ============================================================

metadata <- result$metadata

family_counts <- as.matrix(
  result$family_counts
)

family_ra <- as.matrix(
  result$family_relative_abundance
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


if (nrow(metadata) != 195L) {
  
  stop(
    "Expected 195 samples."
  )
}


# ============================================================
# 5. Use final Figure 3 family filter
#
# Original + A-F scope:
# prevalence >= 10%
# mean relative abundance >= 0.00001
# ============================================================

filter_scope <- metadata$facility %in%
  c(
    "O",
    facility_levels
  )


filter_ids <- metadata$sample_id[
  filter_scope
]


filter_counts <- family_counts[
  filter_ids,
  ,
  drop = FALSE
]


filter_ra <- family_ra[
  filter_ids,
  ,
  drop = FALSE
]


family_prevalence <- colMeans(
  filter_counts > 0
)


family_mean_ra <- colMeans(
  filter_ra
)


keep_family <-
  family_prevalence >= 0.10 &
  family_mean_ra >= 0.00001


if (sum(keep_family) < 2L) {
  
  stop(
    "Too few families passed filtering."
  )
}


# ============================================================
# 6. A-F experimental dataset
# ============================================================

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


ae_meta$cage_id <- factor(
  ae_meta$cage_id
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
    "Expected 36 cages with exactly five mice per cage."
  )
}


# ============================================================
# 7. Mouse-level CLR
# ============================================================

mouse_counts <- family_counts[
  ae_meta$sample_id,
  keep_family,
  drop = FALSE
]


mouse_clr <- clr_transform(
  mouse_counts,
  pseudocount = 0.5
)


# ------------------------------------------------------------
# Cage mean CLR for sensitivity analysis
# ------------------------------------------------------------

cage_ids <- unique(
  as.character(
    ae_meta$cage_id
  )
)


cage_clr <- do.call(
  rbind,
  lapply(
    cage_ids,
    function(cage_id) {
      
      sample_ids <- ae_meta$sample_id[
        as.character(
          ae_meta$cage_id
        ) == cage_id
      ]
      
      
      colMeans(
        mouse_clr[
          sample_ids,
          ,
          drop = FALSE
        ]
      )
    }
  )
)


rownames(
  cage_clr
) <- cage_ids


cage_meta <- ae_meta[
  match(
    cage_ids,
    as.character(
      ae_meta$cage_id
    )
  ),
  c(
    "cage_id",
    "facility",
    "treatment"
  ),
  drop = FALSE
]


rownames(
  cage_meta
) <- as.character(
  cage_meta$cage_id
)


# ============================================================
# 8. PRIMARY MIXED-MODEL ANALYSIS
# ============================================================

mixed_results_list <- vector(
  "list",
  ncol(
    mouse_clr
  )
)


mixed_models <- vector(
  "list",
  ncol(
    mouse_clr
  )
)


names(
  mixed_models
) <- colnames(
  mouse_clr
)


for (j in seq_len(ncol(mouse_clr))) {
  
  family_name <- colnames(
    mouse_clr
  )[j]
  
  
  model_data <- data.frame(
    clr =
      mouse_clr[
        ,
        family_name
      ],
    
    facility =
      ae_meta$facility,
    
    treatment =
      ae_meta$treatment,
    
    cage_id =
      ae_meta$cage_id
  )
  
  
  # Sum contrasts for valid Type III interpretation.
  
  contrasts(
    model_data$facility
  ) <- contr.sum(
    length(
      facility_levels
    )
  )
  
  
  contrasts(
    model_data$treatment
  ) <- contr.sum(
    length(
      treatment_levels
    )
  )
  
  
  mixed_model <- lmerTest::lmer(
    clr ~
      facility *
      treatment +
      (1 | cage_id),
    data = model_data,
    REML = TRUE
  )
  
  
  mixed_models[
    family_name
  ] <- list(
    mixed_model
  )
  
  
  mixed_test <- extract_mixed_interaction(
    mixed_model
  )
  
  
  # ----------------------------------------------------------
  # ICC
  # ----------------------------------------------------------
  
  variance_components <- as.data.frame(
    VarCorr(
      mixed_model
    )
  )
  
  
  cage_variance <- variance_components$vcov[
    variance_components$grp ==
      "cage_id"
  ]
  
  
  residual_variance <- variance_components$vcov[
    variance_components$grp ==
      "Residual"
  ]
  
  
  icc <- cage_variance /
    (
      cage_variance +
        residual_variance
    )
  
  
  # ----------------------------------------------------------
  # Cage-mean sensitivity
  # ----------------------------------------------------------
  
  sensitivity_test <- extract_cage_mean_interaction(
    response =
      cage_clr[
        ,
        family_name
      ],
    metadata =
      cage_meta
  )
  
  
  # ----------------------------------------------------------
  # Naive mouse supportive
  # ----------------------------------------------------------
  
  naive_test <- extract_naive_mouse_interaction(
    response =
      mouse_clr[
        ,
        family_name
      ],
    metadata =
      ae_meta
  )
  
  
  mixed_results_list[[j]] <- data.frame(
    family =
      family_name,
    
    prevalence_percent =
      100 *
      family_prevalence[
        family_name
      ],
    
    mean_percent =
      100 *
      family_mean_ra[
        family_name
      ],
    
    interaction_F =
      mixed_test$interaction_F,
    
    numerator_df =
      mixed_test$numerator_df,
    
    denominator_df =
      mixed_test$denominator_df,
    
    p_value =
      mixed_test$p_value,
    
    ICC =
      icc,
    
    sensitivity_F =
      sensitivity_test$sensitivity_F,
    
    sensitivity_p =
      sensitivity_test$sensitivity_p,
    
    naive_F =
      naive_test$naive_F,
    
    naive_p =
      naive_test$naive_p,
    
    singular =
      lme4::isSingular(
        mixed_model,
        tol = 1e-4
      ),
    
    stringsAsFactors = FALSE
  )
}


interaction_results <- do.call(
  rbind,
  mixed_results_list
)


interaction_results$q_value <- p.adjust(
  interaction_results$p_value,
  method = "BH"
)


interaction_results$sensitivity_q <- p.adjust(
  interaction_results$sensitivity_p,
  method = "BH"
)


interaction_results$naive_q <- p.adjust(
  interaction_results$naive_p,
  method = "BH"
)


interaction_results <- interaction_results[
  order(
    interaction_results$q_value,
    -interaction_results$interaction_F
  ),
  ,
  drop = FALSE
]


write.csv(
  interaction_results,
  file.path(
    statistics_dir,
    "Figure_4_family_interactions_MIXED_MODEL_PRIMARY.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 9. Facility-specific Tempol effects from mixed model
#
# emmeans gives treatment contrasts within each facility.
#
# Define:
#   delta CLR = Tempol - Control
# ============================================================

effect_results_list <- vector(
  "list",
  length(
    mixed_models
  )
)


effect_counter <- 0L


for (family_name in names(mixed_models)) {
  
  model <- mixed_models[
    family_name
  ][[1]]
  
  
  emm <- emmeans(
    model,
    ~ treatment | facility,
    lmer.df = "kenward-roger"
  )
  
  
  contrasts_facility <- contrast(
    emm,
    method = list(
      "Tempol - Control" = c(
        -1,
        1
      )
    ),
    adjust = "none"
  )
  
  
  contrast_df <- as.data.frame(
    summary(
      contrasts_facility,
      infer = c(
        TRUE,
        TRUE
      )
    )
  )
  
  
  contrast_df$family <-
    family_name
  
  
  effect_counter <-
    effect_counter +
    1L
  
  
  effect_results_list[
    effect_counter
  ] <- list(
    contrast_df
  )
}


facility_effects <- do.call(
  rbind,
  effect_results_list
)


names(
  facility_effects
)[
  names(
    facility_effects
  ) == "estimate"
] <- "delta_clr"


facility_effects <- merge(
  facility_effects,
  interaction_results[
    ,
    c(
      "family",
      "q_value",
      "interaction_F",
      "ICC",
      "prevalence_percent",
      "mean_percent"
    ),
    drop = FALSE
  ],
  by = "family",
  all.x = TRUE,
  sort = FALSE
)


write.csv(
  facility_effects,
  file.path(
    statistics_dir,
    "Figure_4_facility_specific_effects_MIXED_MODEL.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 10. Primary significance and exploratory display set
# ============================================================

significant_interactions <- interaction_results[
  interaction_results$q_value < 0.05,
  ,
  drop = FALSE
]


exploratory_interactions <- interaction_results[
  interaction_results$q_value < 0.10,
  ,
  drop = FALSE
]


write.csv(
  significant_interactions,
  file.path(
    statistics_dir,
    "Figure_4_FDR_significant_MIXED_MODEL_interactions.csv"
  ),
  row.names = FALSE
)


write.csv(
  exploratory_interactions,
  file.path(
    statistics_dir,
    "Figure_4_exploratory_q_lt_0.10_interactions.csv"
  ),
  row.names = FALSE
)


cat(
  "\nPrimary FDR-significant interactions:",
  nrow(significant_interactions),
  "\n"
)


cat(
  "Exploratory q<0.10 interactions:",
  nrow(exploratory_interactions),
  "\n"
)


# ------------------------------------------------------------
# Figure display set
#
# IMPORTANT:
# q < 0.10 is used ONLY for visualization/exploration.
# It is NOT called statistically significant.
# ------------------------------------------------------------

if (nrow(exploratory_interactions) > 0L) {
  
  display_interactions <- exploratory_interactions
  
} else {
  
  warning(
    paste(
      "No family had q < 0.10;",
      "displaying five lowest-q families for visualization only."
    )
  )
  
  display_interactions <- head(
    interaction_results,
    5L
  )
}


displayed_families <- display_interactions$family


# ============================================================
# FIGURE 4A
# Facility-specific Tempol response heatmap
#
# Exploratory families selected by mixed-model q-value.
# ============================================================

heatmap_data <- facility_effects[
  facility_effects$family %in%
    displayed_families,
  ,
  drop = FALSE
]


effect_matrix <- matrix(
  NA_real_,
  nrow = length(displayed_families),
  ncol = length(facility_levels),
  dimnames = list(
    displayed_families,
    facility_levels
  )
)


for (family_name in displayed_families) {
  
  for (facility_name in facility_levels) {
    
    effect_matrix[
      family_name,
      facility_name
    ] <- heatmap_data$delta_clr[
      heatmap_data$family ==
        family_name &
        as.character(
          heatmap_data$facility
        ) ==
        facility_name
    ]
  }
}


if (nrow(effect_matrix) >= 2L) {
  
  clustering <- hclust(
    dist(effect_matrix),
    method = "complete"
  )
  
  family_order <- rownames(
    effect_matrix
  )[
    clustering$order
  ]
  
} else {
  
  family_order <- rownames(
    effect_matrix
  )
}


heatmap_data$family_label <- factor(
  clean_taxon_name(
    heatmap_data$family
  ),
  levels = clean_taxon_name(
    rev(family_order)
  )
)


heatmap_data$facility <- factor(
  as.character(
    heatmap_data$facility
  ),
  levels = facility_levels
)


heatmap_limit <- max(
  abs(
    heatmap_data$delta_clr
  ),
  na.rm = TRUE
)


figure_4A <- ggplot(
  heatmap_data,
  aes(
    facility,
    family_label,
    fill = delta_clr
  )
) +
  
  geom_tile(
    colour = "white",
    linewidth = 0.6
  ) +
  
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(
      -heatmap_limit,
      heatmap_limit
    ),
    name = expression(
      Delta * "CLR"
    )
  ) +
  
  labs(
    x = "Facility",
    y = NULL,
    subtitle = "Mixed-model interaction families with FDR q < 0.10"
  ) +
  
  base_theme +
  
  theme(
    axis.text.x = element_text(
      face = "bold"
    ),
    axis.text.y = element_text(
      face = "italic",
      size = 9
    ),
    plot.subtitle = element_text(
      size = 9
    )
  )


figure_4A_height <- max(
  3.8,
  2.3 +
    0.40 *
    length(displayed_families)
)


save_panel(
  figure_4A,
  "Figure_4A_exploratory_interaction_heatmap",
  5.8,
  figure_4A_height
)


# ============================================================
# FIGURE 4B
# Mixed-model interaction strength
#
# Shows exact q values.
# ============================================================

figure_4B_data <- display_interactions


figure_4B_data$family_label <- factor(
  clean_taxon_name(
    figure_4B_data$family
  ),
  levels = clean_taxon_name(
    figure_4B_data$family[
      order(
        figure_4B_data$interaction_F
      )
    ]
  )
)


figure_4B_data$q_label <- sprintf(
  "q=%.3f",
  figure_4B_data$q_value
)


figure_4B <- ggplot(
  figure_4B_data,
  aes(
    interaction_F,
    family_label
  )
) +
  
  geom_segment(
    aes(
      x = 0,
      xend = interaction_F,
      yend = family_label
    ),
    colour = "#B7C4CE",
    linewidth = 0.9
  ) +
  
  geom_point(
    size = 3.3,
    colour = "#A23B3B"
  ) +
  
  geom_text(
    aes(
      x = interaction_F + 0.12,
      label = q_label
    ),
    hjust = 0,
    size = 3.2
  ) +
  
  scale_x_continuous(
    limits = c(
      0,
      max(
        figure_4B_data$interaction_F
      ) *
        1.35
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
      "Facility × Treatment interaction\n",
      "mixed-model F statistic"
    ),
    y = NULL,
    subtitle = "Exploratory family-level responses"
  ) +
  
  base_theme +
  
  theme(
    axis.text.y = element_text(
      face = "italic",
      size = 9
    ),
    plot.subtitle = element_text(
      size = 9
    )
  )


figure_4B_height <- figure_4A_height


save_panel(
  figure_4B,
  "Figure_4B_exploratory_interaction_strength",
  5.6,
  figure_4B_height
)


# ============================================================
# FIGURE 4C
# Representative exploratory families
#
# Visualization:
#   boxplots = individual mouse distributions
#   small transparent points = individual mice
#   large diamonds = cage means
#
# Statistical inference remains based on the mixed-effects model:
#   CLR ~ facility * treatment + (1 | cage_id)
# ============================================================

representative_candidates <- display_interactions[
  display_interactions$prevalence_percent >= 50,
  ,
  drop = FALSE
]


if (nrow(representative_candidates) < 4L) {
  
  representative_candidates <- display_interactions
}


representative_candidates <- representative_candidates[
  order(
    representative_candidates$q_value,
    -representative_candidates$interaction_F
  ),
  ,
  drop = FALSE
]


representative_families <- head(
  representative_candidates$family,
  4L
)


representative_mouse_list <- list()
representative_cage_list <- list()


for (i in seq_along(representative_families)) {
  
  family_name <- representative_families[i]
  
  
  mouse_piece <- data.frame(
    sample_id = ae_meta$sample_id,
    cage_id = as.character(
      ae_meta$cage_id
    ),
    facility = ae_meta$facility,
    treatment = ae_meta$treatment,
    family = family_name,
    clr = mouse_clr[
      ,
      family_name
    ],
    stringsAsFactors = FALSE
  )
  
  
  cage_piece <- aggregate(
    clr ~
      cage_id +
      facility +
      treatment +
      family,
    data = mouse_piece,
    FUN = mean
  )
  
  
  representative_mouse_list[[i]] <-
    mouse_piece
  
  representative_cage_list[[i]] <-
    cage_piece
}


representative_mouse <- do.call(
  rbind,
  representative_mouse_list
)


representative_cage <- do.call(
  rbind,
  representative_cage_list
)


# ------------------------------------------------------------
# Labels
# ------------------------------------------------------------

representative_mouse$family_label <- factor(
  clean_taxon_name(
    representative_mouse$family
  ),
  levels = clean_taxon_name(
    representative_families
  )
)


representative_cage$family_label <- factor(
  clean_taxon_name(
    representative_cage$family
  ),
  levels = clean_taxon_name(
    representative_families
  )
)


representative_mouse$facility_label <- factor(
  facility_labels[
    as.character(
      representative_mouse$facility
    )
  ],
  levels = unname(
    facility_labels
  )
)


representative_cage$facility_label <- factor(
  facility_labels[
    as.character(
      representative_cage$facility
    )
  ],
  levels = unname(
    facility_labels
  )
)


representative_mouse$treatment <- factor(
  representative_mouse$treatment,
  levels = treatment_levels
)


representative_cage$treatment <- factor(
  representative_cage$treatment,
  levels = treatment_levels
)


# ============================================================
# Plot
# ============================================================

figure_4C <- ggplot(
  representative_mouse,
  aes(
    facility_label,
    clr,
    colour = treatment
  )
) +
  
  # ----------------------------------------------------------
# Individual-mouse distribution
# ----------------------------------------------------------

geom_boxplot(
  aes(
    group = interaction(
      facility_label,
      treatment
    )
  ),
  position = position_dodge(
    width = 0.74
  ),
  width = 0.58,
  outlier.shape = NA,
  fill = NA,
  linewidth = 0.65
) +
  
  # ----------------------------------------------------------
# Individual mice
# ----------------------------------------------------------

geom_point(
  position = position_jitterdodge(
    jitter.width = 0.09,
    dodge.width = 0.74
  ),
  size = 1.15,
  alpha = 0.22
) +
  
  # ----------------------------------------------------------
# Cage means
# ----------------------------------------------------------

geom_point(
  data = representative_cage,
  aes(
    facility_label,
    clr,
    fill = treatment
  ),
  position = position_dodge(
    width = 0.74
  ),
  shape = 23,
  colour = "black",
  size = 3.6,
  stroke = 0.75,
  inherit.aes = FALSE
) +
  
  facet_wrap(
    ~ family_label,
    ncol = 2,
    scales = "free_y"
  ) +
  
  scale_colour_manual(
    values = treatment_colors
  ) +
  
  scale_fill_manual(
    values = treatment_colors
  ) +
  
  labs(
    x = "Facility",
    y = "CLR-transformed abundance",
    colour = NULL,
    fill = NULL
  ) +
  
  base_theme +
  
  theme(
    legend.position = "top",
    axis.text.x = element_text(
      face = "bold",
      size = 8
    ),
    strip.text = element_text(
      face = "italic"
    ),
    panel.spacing = grid::unit(
      1,
      "lines"
    )
  )


save_panel(
  figure_4C,
  "Figure_4C_representative_exploratory_families",
  7.4,
  5.8
)


# ------------------------------------------------------------
# Save plotted values
# ------------------------------------------------------------

write.csv(
  representative_mouse,
  file.path(
    statistics_dir,
    "Figure_4C_representative_mouse_values.csv"
  ),
  row.names = FALSE
)


write.csv(
  representative_cage,
  file.path(
    statistics_dir,
    "Figure_4C_representative_cage_values.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 11. Primary vs sensitivity audit
# ============================================================

interaction_results$primary_significant <-
  interaction_results$q_value < 0.05


interaction_results$exploratory_q_lt_0.10 <-
  interaction_results$q_value < 0.10


interaction_results$cage_mean_significant <-
  interaction_results$sensitivity_q < 0.05


interaction_results$naive_mouse_significant <-
  interaction_results$naive_q < 0.05


write.csv(
  interaction_results,
  file.path(
    statistics_dir,
    "Figure_4_primary_vs_sensitivity_audit.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 12. Combined Figure 4
# ============================================================

combined_figure <- (
  figure_4A |
    figure_4B
) /
  figure_4C +
  
  plot_layout(
    heights = c(
      0.9,
      1.25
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


combined_height <- max(
  9.5,
  figure_4A_height +
    5.4
)


ggsave(
  file.path(
    figure_root,
    "Figure_4_MIXED_MODEL_FINAL_n195.pdf"
  ),
  combined_figure,
  width = 12,
  height = combined_height,
  units = "in",
  device = grDevices::pdf,
  useDingbats = FALSE,
  bg = "white"
)


ggsave(
  file.path(
    figure_root,
    "Figure_4_MIXED_MODEL_FINAL_n195.png"
  ),
  combined_figure,
  width = 12,
  height = combined_height,
  units = "in",
  dpi = 600,
  bg = "white"
)


combined_saved <- TRUE


# ============================================================
# 13. Save updated object
# ============================================================

saveRDS(
  list(
    
    mouse_clr =
      mouse_clr,
    
    cage_clr =
      cage_clr,
    
    interaction_results =
      interaction_results,
    
    significant_interactions =
      significant_interactions,
    
    exploratory_interactions =
      exploratory_interactions,
    
    facility_effects =
      facility_effects,
    
    displayed_interactions =
      display_interactions,
    
    representative_families =
      representative_families,
    
    representative_mouse =
      representative_mouse,
    
    representative_cage =
      representative_cage,
    
    figure_4A =
      figure_4A,
    
    figure_4B =
      figure_4B,
    
    figure_4C =
      figure_4C,
    
    combined_figure =
      combined_figure
  ),
  
  file.path(
    object_dir,
    "Figure_4_MIXED_MODEL_n195_results.rds"
  ),
  
  compress = "xz"
)


# ============================================================
# 14. FINAL SUMMARY
# ============================================================

cat("\n")
cat("====================================================\n")
cat("STEP 9 — FIGURE 4 — MIXED MODEL PRIMARY\n")
cat("====================================================\n")


cat(
  "Experimental mice:",
  nrow(ae_meta),
  "\n"
)


cat(
  "Cages:",
  length(cage_sizes),
  "\n"
)


cat(
  "Families tested:",
  nrow(interaction_results),
  "\n"
)


cat(
  "\nPRIMARY FDR q<0.05:",
  sum(
    interaction_results$q_value < 0.05,
    na.rm = TRUE
  ),
  "\n"
)


cat(
  "EXPLORATORY q<0.10:",
  sum(
    interaction_results$q_value < 0.10,
    na.rm = TRUE
  ),
  "\n"
)


cat(
  "Cage-mean FDR q<0.05:",
  sum(
    interaction_results$sensitivity_q < 0.05,
    na.rm = TRUE
  ),
  "\n"
)


cat(
  "Naive mouse FDR q<0.05:",
  sum(
    interaction_results$naive_q < 0.05,
    na.rm = TRUE
  ),
  "\n"
)


cat("\n")
cat("DISPLAYED EXPLORATORY FAMILIES\n")
cat("---------------------------------------------\n")


print(
  display_interactions[
    ,
    c(
      "family",
      "interaction_F",
      "p_value",
      "q_value",
      "ICC",
      "prevalence_percent",
      "mean_percent"
    ),
    drop = FALSE
  ],
  row.names = FALSE,
  digits = 4
)


cat("\n")
cat("REPRESENTATIVE FAMILIES\n")
cat("---------------------------------------------\n")

print(
  representative_families
)


cat(
  "\nFinal Figure:\n",
  normalizePath(
    file.path(
      figure_root,
      "Figure_4_MIXED_MODEL_FINAL_n195.pdf"
    )
  ),
  "\n",
  sep = ""
)


cat("\n")
cat("====================================================\n")
cat("STEP 9 PANELS CREATED\n")
cat("====================================================\n")