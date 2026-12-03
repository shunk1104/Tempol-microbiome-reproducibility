# ============================================================
# Tempol microbiome raw-data pipeline v7
# Step 6: A-F body-weight analysis and Figure 1 panels
#
# FINAL n = 195 microbiome dataset
#
# Statistical unit for body-weight analysis:
#   cage
#
# Primary analysis:
#   Facilities A-F
#
# Sensitivity analyses:
#   A-E
#   leave-one-SPF-facility-out
# ============================================================


# ------------------------------------------------------------
# 0. Packages
# ------------------------------------------------------------

required_packages <- c(
  "ggplot2",
  "lme4",
  "lmerTest",
  "emmeans",
  "splines"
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
library(lme4)
library(lmerTest)
library(emmeans)
library(splines)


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

output_dir <- file.path(results_dir, "body_weight")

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
# 3. Validate Step 5 object
# ------------------------------------------------------------

required_elements <- c(
  "sample_metadata",
  "weight",
  "weight_cages"
)


missing_elements <- setdiff(
  required_elements,
  names(analysis_data)
)


if (length(missing_elements) > 0L) {
  
  stop(
    "Step 5 analysis object lacks required element(s): ",
    paste(
      missing_elements,
      collapse = ", "
    )
  )
}


sample_metadata <- analysis_data$sample_metadata


if (nrow(sample_metadata) != 195L) {
  
  stop(
    "Expected 195 samples in Step 5 object; found ",
    nrow(sample_metadata),
    "."
  )
}


expected_microbiome_design <- matrix(
  c(
    15, 15,
    15, 15,
    15, 15,
    15, 15,
    15, 15,
    15, 15
  ),
  nrow = 6L,
  byrow = TRUE,
  dimnames = list(
    LETTERS[1:6],
    c(
      "Control",
      "Tempol"
    )
  )
)


observed_microbiome_design <- table(
  factor(
    as.character(sample_metadata$facility),
    levels = LETTERS[1:6]
  ),
  factor(
    as.character(sample_metadata$treatment),
    levels = c(
      "Control",
      "Tempol"
    )
  )
)


if (
  !all(
    observed_microbiome_design ==
    expected_microbiome_design
  )
) {
  
  stop(
    paste(
      "Step 5 A-F microbiome design is not",
      "15 Control + 15 Tempol per facility."
    )
  )
}


# Original cohort must also be present.

original_n <- sum(
  as.character(sample_metadata$facility) == "O" &
    as.character(sample_metadata$treatment) == "Original"
)


if (original_n != 15L) {
  
  stop(
    "Expected 15 Original samples; found ",
    original_n,
    "."
  )
}


# ------------------------------------------------------------
# 4. Constants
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


status_colors <- c(
  `non-SPF` = "#A23B3B",
  SPF = "#183B56"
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
# 5. Helper functions
# ------------------------------------------------------------

save_panel <- function(
    plot,
    filename,
    width,
    height,
    dpi = 600
) {
  
  pdf_path <- file.path(
    panel_dir,
    paste0(
      filename,
      ".pdf"
    )
  )
  
  png_path <- file.path(
    panel_dir,
    paste0(
      filename,
      ".png"
    )
  )
  
  
  ggsave(
    pdf_path,
    plot,
    width = width,
    height = height,
    units = "in",
    device = grDevices::pdf,
    useDingbats = FALSE,
    bg = "white"
  )
  
  
  ggsave(
    png_path,
    plot,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    bg = "white"
  )
}


anova_to_df <- function(
    x,
    model_name
) {
  
  out <- as.data.frame(
    x
  )
  
  out$term <- rownames(
    out
  )
  
  rownames(out) <- NULL
  
  out$model <- model_name
  
  out[
    ,
    c(
      "model",
      "term",
      setdiff(
        names(out),
        c(
          "model",
          "term"
        )
      )
    ),
    drop = FALSE
  ]
}


prepare_weight <- function(
    weight,
    facilities
) {
  
  required <- c(
    "cage_id",
    "facility",
    "treatment",
    "day",
    "cage_mean_weight_g"
  )
  
  
  missing <- setdiff(
    required,
    names(weight)
  )
  
  
  if (length(missing) > 0L) {
    
    stop(
      "Weight table lacks: ",
      paste(
        missing,
        collapse = ", "
      )
    )
  }
  
  
  weight <- subset(
    weight,
    as.character(facility) %in% facilities &
      as.character(treatment) %in%
      treatment_levels
  )
  
  
  weight$facility <- factor(
    as.character(weight$facility),
    levels = facilities
  )
  
  
  weight$treatment <- factor(
    as.character(weight$treatment),
    levels = treatment_levels
  )
  
  
  weight$cage_id <- factor(
    as.character(weight$cage_id)
  )
  
  
  weight <- weight[
    order(
      weight$cage_id,
      weight$day
    ),
    ,
    drop = FALSE
  ]
  
  
  if (
    anyNA(weight$day) ||
    anyNA(weight$cage_mean_weight_g)
  ) {
    
    stop(
      "Missing day or body-weight values detected."
    )
  }
  
  
  if (
    any(
      weight$cage_mean_weight_g <= 0
    )
  ) {
    
    stop(
      "Non-positive body-weight value detected."
    )
  }
  
  
  if (
    anyDuplicated(
      weight[
        c(
          "cage_id",
          "day"
        )
      ]
    )
  ) {
    
    stop(
      "Duplicate cage/day combinations detected."
    )
  }
  
  
  baseline <- weight[
    weight$day == 0,
    c(
      "cage_id",
      "cage_mean_weight_g"
    )
  ]
  
  
  if (
    anyDuplicated(
      baseline$cage_id
    )
  ) {
    
    stop(
      "More than one day-0 value per cage."
    )
  }
  
  
  expected_cages <- unique(
    as.character(
      weight$cage_id
    )
  )
  
  
  if (
    !setequal(
      as.character(
        baseline$cage_id
      ),
      expected_cages
    )
  ) {
    
    stop(
      "At least one cage lacks a day-0 baseline weight."
    )
  }
  
  
  baseline_by_cage <- setNames(
    baseline$cage_mean_weight_g,
    as.character(
      baseline$cage_id
    )
  )
  
  
  weight$baseline_weight_g <- unname(
    baseline_by_cage[
      as.character(
        weight$cage_id
      )
    ]
  )
  
  
  if (
    anyNA(
      weight$baseline_weight_g
    )
  ) {
    
    stop(
      "Missing baseline weight after matching."
    )
  }
  
  
  weight$relative_weight <-
    weight$cage_mean_weight_g /
    weight$baseline_weight_g
  
  
  weight$percent_weight_gain <-
    100 *
    (
      weight$relative_weight -
        1
    )
  
  
  # Maximum planned observation time = day 62.
  
  weight$time_scaled <-
    weight$day /
    62
  
  
  weight
}


fit_weight_models <- function(
    weight,
    facilities,
    analysis_label
) {
  
  model_data <- subset(
    weight,
    day > 0
  )
  
  
  model_data$facility <- factor(
    as.character(
      model_data$facility
    ),
    levels = facilities
  )
  
  
  model_data$treatment <- factor(
    as.character(
      model_data$treatment
    ),
    levels = treatment_levels
  )
  
  
  model_data$baseline_centered <-
    model_data$baseline_weight_g -
    mean(
      model_data$baseline_weight_g
    )
  
  
  contrasts(
    model_data$facility
  ) <- contr.sum(
    length(
      facilities
    )
  )
  
  
  contrasts(
    model_data$treatment
  ) <- contr.sum(
    length(
      treatment_levels
    )
  )
  
  
  fit_absolute <- lmer(
    cage_mean_weight_g ~
      baseline_centered +
      facility *
      treatment *
      ns(
        time_scaled,
        df = 3
      ) +
      (
        1 +
          time_scaled |
          cage_id
      ),
    data = model_data,
    REML = FALSE,
    control = lmerControl(
      optimizer = "bobyqa",
      optCtrl = list(
        maxfun = 200000
      )
    )
  )
  
  
  fit_relative <- lmer(
    relative_weight ~
      facility *
      treatment *
      ns(
        time_scaled,
        df = 3
      ) +
      (
        1 +
          time_scaled |
          cage_id
      ),
    data = model_data,
    REML = FALSE,
    control = lmerControl(
      optimizer = "bobyqa",
      optCtrl = list(
        maxfun = 200000
      )
    )
  )
  
  
  absolute_anova <- anova(
    fit_absolute,
    type = 3,
    ddf = "Satterthwaite"
  )
  
  
  relative_anova <- anova(
    fit_relative,
    type = 3,
    ddf = "Satterthwaite"
  )
  
  
  # Prespecified treatment effect at day 55.
  
  emm55 <- emmeans(
    fit_relative,
    ~ treatment |
      facility,
    at = list(
      time_scaled =
        55 /
        62
    )
  )
  
  
  effects55 <- contrast(
    emm55,
    method = list(
      "Control - Tempol" =
        c(
          1,
          -1
        )
    )
  )
  
  
  effects55_df <- as.data.frame(
    summary(
      effects55,
      infer = c(
        TRUE,
        TRUE
      ),
      adjust = "none"
    )
  )
  
  
  effects55_df$p_holm <-
    p.adjust(
      effects55_df$p.value,
      method = "holm"
    )
  
  
  effects55_df$analysis <-
    analysis_label
  
  
  # Combine facility-specific contrasts.
  
  effects55_combined <- update(
    effects55,
    by = NULL
  )
  
  
  n_spf <-
    length(
      facilities
    ) -
    1L
  
  
  a_vs_spf_coefficients <- c(
    1,
    rep(
      -1 /
        n_spf,
      n_spf
    )
  )
  
  
  a_vs_spf <- contrast(
    effects55_combined,
    method = list(
      "A versus mean(SPF facilities)" =
        a_vs_spf_coefficients
    )
  )
  
  
  a_vs_spf_df <- as.data.frame(
    summary(
      a_vs_spf,
      infer = c(
        TRUE,
        TRUE
      ),
      adjust = "none"
    )
  )
  
  
  a_vs_spf_df$analysis <-
    analysis_label
  
  
  pairwise_facilities <- pairs(
    effects55_combined,
    adjust = "tukey"
  )
  
  
  pairwise_df <- as.data.frame(
    summary(
      pairwise_facilities,
      infer = c(
        TRUE,
        TRUE
      )
    )
  )
  
  
  pairwise_df$analysis <-
    analysis_label
  
  
  convergence_messages <- c(
    fit_absolute@optinfo$conv$lme4$messages,
    fit_relative@optinfo$conv$lme4$messages
  )
  
  
  convergence_messages <-
    convergence_messages[
      !is.na(
        convergence_messages
      )
    ]
  
  
  list(
    data = model_data,
    fit_absolute = fit_absolute,
    fit_relative = fit_relative,
    absolute_anova = absolute_anova,
    relative_anova = relative_anova,
    effects55 = effects55,
    effects55_df = effects55_df,
    a_vs_spf = a_vs_spf,
    a_vs_spf_df = a_vs_spf_df,
    pairwise_df = pairwise_df,
    singular_absolute = isSingular(
      fit_absolute,
      tol = 1e-4
    ),
    singular_relative = isSingular(
      fit_relative,
      tol = 1e-4
    ),
    convergence_messages =
      convergence_messages
  )
}


# ------------------------------------------------------------
# 6. Prepare A-F and A-E weight datasets
# ------------------------------------------------------------

weight_A_F <- prepare_weight(
  analysis_data$weight,
  facility_levels
)


weight_A_E <- prepare_weight(
  analysis_data$weight,
  LETTERS[1:5]
)


# ------------------------------------------------------------
# 7. Weight-design QC
# ------------------------------------------------------------

cat(
  "\n===== BODY-WEIGHT DESIGN QC =====\n"
)


cat(
  "A-F observations:",
  nrow(weight_A_F),
  "\n"
)


cat(
  "A-F cages:",
  length(
    unique(
      weight_A_F$cage_id
    )
  ),
  "\n"
)


cat(
  "\nObservations by facility/treatment:\n"
)


print(
  table(
    weight_A_F$facility,
    weight_A_F$treatment
  )
)


cat(
  "\nUnique cages by facility/treatment:\n"
)


print(
  with(
    weight_A_F,
    tapply(
      as.character(
        cage_id
      ),
      list(
        facility,
        treatment
      ),
      function(x) {
        length(
          unique(x)
        )
      }
    )
  )
)


if (
  nrow(weight_A_F) != 540L
) {
  
  stop(
    "Expected 540 A-F body-weight observations; found ",
    nrow(weight_A_F),
    "."
  )
}


if (
  length(
    unique(
      weight_A_F$cage_id
    )
  ) != 36L
) {
  
  stop(
    "Expected 36 A-F cages."
  )
}


cages_per_group <- with(
  weight_A_F,
  tapply(
    as.character(
      cage_id
    ),
    list(
      facility,
      treatment
    ),
    function(x) {
      length(
        unique(x)
      )
    }
  )
)


if (
  any(
    cages_per_group != 3L
  )
) {
  
  stop(
    paste(
      "Expected exactly 3 cages for every",
      "facility x treatment group."
    )
  )
}


# ------------------------------------------------------------
# Longitudinal measurement-schedule QC
#
# Facilities were measured on different schedules:
# A/D = 16 time points
# B/C = 14 time points
# E/F = 15 time points
#
# The important requirement is that all six cages within
# a facility share the same measurement schedule.
# ------------------------------------------------------------

measurements_per_cage <- data.frame(
  cage_id = names(table(weight_A_F$cage_id)),
  n_measurements = as.integer(table(weight_A_F$cage_id)),
  stringsAsFactors = FALSE
)

measurements_per_cage$facility <- sub(
  "_.*$",
  "",
  measurements_per_cage$cage_id
)

cat("\nMeasurements per cage:\n")
print(
  measurements_per_cage,
  row.names = FALSE
)

facility_measurement_counts <- aggregate(
  n_measurements ~ facility,
  data = measurements_per_cage,
  FUN = function(x) {
    paste(sort(unique(x)), collapse = ",")
  }
)

cat("\nMeasurement counts by facility:\n")
print(
  facility_measurement_counts,
  row.names = FALSE
)

# Every cage within a facility must have the same number of measurements.
facility_count_variation <- tapply(
  measurements_per_cage$n_measurements,
  measurements_per_cage$facility,
  function(x) length(unique(x))
)

if (any(facility_count_variation != 1L)) {
  stop(
    "At least one facility has inconsistent numbers of measurements across cages."
  )
}

# Stronger check:
# all six cages within a facility must have exactly the same measured days.
for (f in facility_levels) {
  
  facility_cages <- unique(
    as.character(
      weight_A_F$cage_id[
        as.character(weight_A_F$facility) == f
      ]
    )
  )
  
  reference_days <- sort(
    unique(
      weight_A_F$day[
        as.character(weight_A_F$cage_id) == facility_cages[1]
      ]
    )
  )
  
  for (cage in facility_cages[-1]) {
    
    cage_days <- sort(
      unique(
        weight_A_F$day[
          as.character(weight_A_F$cage_id) == cage
        ]
      )
    )
    
    if (!identical(reference_days, cage_days)) {
      stop(
        "Measurement-day schedule differs among cages within facility ",
        f,
        "."
      )
    }
  }
}

cat("\nLONGITUDINAL SCHEDULE QC PASSED\n")


# ------------------------------------------------------------
# 8. Fit primary and sensitivity models
# ------------------------------------------------------------

result_A_F <- fit_weight_models(
  weight_A_F,
  facility_levels,
  "A-F primary"
)


result_A_E <- fit_weight_models(
  weight_A_E,
  LETTERS[1:5],
  "A-E sensitivity"
)


# ------------------------------------------------------------
# 9. Leave-one-SPF-facility-out sensitivity
# ------------------------------------------------------------

effects_A_F_combined <- update(
  result_A_F$effects55,
  by = NULL
)


lofo_methods <- list()


for (
  omitted in LETTERS[2:6]
) {
  
  retained <- setdiff(
    LETTERS[2:6],
    omitted
  )
  
  
  coefficients <- setNames(
    rep(
      0,
      6
    ),
    LETTERS[1:6]
  )
  
  
  coefficients["A"] <- 1
  
  
  coefficients[
    retained
  ] <- -1 /
    length(
      retained
    )
  
  
  lofo_methods[[paste0("A vs SPF mean, omitting ", omitted)]] <- coefficients
}


lofo <- contrast(
  effects_A_F_combined,
  method = lofo_methods
)


lofo_df <- as.data.frame(
  summary(
    lofo,
    infer = c(
      TRUE,
      TRUE
    ),
    adjust = "none"
  )
)


lofo_df$p_holm_5 <- p.adjust(
  lofo_df$p.value,
  method = "holm"
)


# ------------------------------------------------------------
# 10. Figure 1B
#     Cage-level longitudinal weight trajectories
# ------------------------------------------------------------

weight_A_F$facility_label <- factor(
  facility_labels[
    as.character(
      weight_A_F$facility
    )
  ],
  levels = unname(
    facility_labels
  )
)


summary_raw <- aggregate(
  relative_weight ~
    facility_label +
    treatment +
    day,
  data = weight_A_F,
  FUN = function(x) {
    c(
      mean = mean(x),
      sem =
        sd(x) /
        sqrt(
          length(x)
        )
    )
  }
)


weight_summary <- data.frame(
  facility_label =
    summary_raw$facility_label,
  treatment =
    summary_raw$treatment,
  day =
    summary_raw$day,
  mean =
    summary_raw$relative_weight[
      ,
      "mean"
    ],
  sem =
    summary_raw$relative_weight[
      ,
      "sem"
    ]
)


figure_1B <- ggplot() +
  
  geom_line(
    data = weight_A_F,
    aes(
      day,
      relative_weight,
      colour = treatment,
      group = cage_id
    ),
    linewidth = 0.35,
    alpha = 0.22
  ) +
  
  geom_ribbon(
    data = weight_summary,
    aes(
      day,
      ymin = mean - sem,
      ymax = mean + sem,
      fill = treatment,
      group = treatment
    ),
    alpha = 0.14,
    colour = NA
  ) +
  
  geom_line(
    data = weight_summary,
    aes(
      day,
      mean,
      colour = treatment,
      group = treatment
    ),
    linewidth = 1.15
  ) +
  
  geom_point(
    data = weight_summary,
    aes(
      day,
      mean,
      colour = treatment
    ),
    size = 1.05
  ) +
  
  facet_wrap(
    ~ facility_label,
    ncol = 3,
    scales = "fixed"
  ) +
  
  scale_colour_manual(
    values =
      treatment_colors
  ) +
  
  scale_fill_manual(
    values =
      treatment_colors
  ) +
  
  scale_x_continuous(
    breaks = c(
      0,
      15,
      30,
      45,
      60
    ),
    limits = c(
      0,
      62
    ),
    expand =
      expansion(
        mult =
          c(
            0.01,
            0.02
          )
      )
  ) +
  
  scale_y_continuous(
    breaks =
      seq(
        1.0,
        1.9,
        0.2
      ),
    limits =
      c(
        0.97,
        1.90
      ),
    expand =
      expansion(
        mult =
          c(
            0,
            0.02
          )
      )
  ) +
  
  labs(
    x = "Day",
    y = "Relative body weight",
    colour = NULL,
    fill = NULL
  ) +
  
  base_theme +
  
  theme(
    legend.position = "top",
    legend.justification = "left",
    panel.spacing =
      grid::unit(
        1.0,
        "lines"
      )
  )


save_panel(
  figure_1B,
  "Figure_1B_weight_trajectories_A_F",
  8.3,
  5.5
)


# ------------------------------------------------------------
# 11. Figure 1C
#     Adjusted Tempol effect at day 55
# ------------------------------------------------------------

figure_1C_data <-
  result_A_F$effects55_df


figure_1C_data$facility_label <- factor(
  facility_labels[
    as.character(
      figure_1C_data$facility
    )
  ],
  levels = rev(
    unname(
      facility_labels
    )
  )
)


figure_1C_data$status <- ifelse(
  as.character(
    figure_1C_data$facility
  ) == "A",
  "non-SPF",
  "SPF"
)


figure_1C_data$estimate_pp <-
  100 *
  figure_1C_data$estimate


figure_1C_data$lower_pp <-
  100 *
  figure_1C_data$lower.CL


figure_1C_data$upper_pp <-
  100 *
  figure_1C_data$upper.CL


label_offset <-
  0.035 *
  diff(
    range(
      c(
        0,
        figure_1C_data$upper_pp
      )
    )
  )


if (
  !is.finite(
    label_offset
  ) ||
  label_offset == 0
) {
  
  label_offset <- 0.5
}


x_upper <- max(
  figure_1C_data$upper_pp +
    label_offset
) + 7


figure_1C <- ggplot(
  figure_1C_data,
  aes(
    estimate_pp,
    facility_label,
    colour = status
  )
) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.6,
    colour = "grey55"
  ) +
  
  geom_errorbar(
    aes(
      xmin = lower_pp,
      xmax = upper_pp
    ),
    orientation = "y",
    width = 0.16,
    linewidth = 0.9
  ) +
  
  geom_point(
    size = 3.2
  ) +
  
  geom_text(
    aes(
      x =
        upper_pp +
        label_offset,
      label =
        sprintf(
          "%.1f",
          estimate_pp
        )
    ),
    hjust = 0,
    colour = "black",
    size = 3.4,
    fontface = "bold"
  ) +
  
  scale_colour_manual(
    values =
      status_colors
  ) +
  
  scale_x_continuous(
    breaks =
      seq(
        0,
        ceiling(
          x_upper /
            10
        ) *
          10,
        10
      ),
    limits =
      c(
        min(
          0,
          min(
            figure_1C_data$lower_pp
          ) -
            2
        ),
        x_upper
      ),
    expand =
      expansion(
        mult =
          c(
            0.01,
            0
          )
      )
  ) +
  
  labs(
    x =
      paste0(
        "Tempol effect at day 55\n",
        "(Control - Tempol, percentage points)"
      ),
    y = NULL
  ) +
  
  base_theme +
  
  theme(
    legend.position = "none",
    axis.text.y =
      element_text(
        face = "bold"
      )
  )


save_panel(
  figure_1C,
  "Figure_1C_day55_weight_effect_A_F",
  5.0,
  3.6
)


# ------------------------------------------------------------
# 12. Export statistical tables
# ------------------------------------------------------------

write.csv(
  anova_to_df(
    result_A_F$absolute_anova,
    "A-F baseline-adjusted absolute weight"
  ),
  file.path(
    statistics_dir,
    "Table_weight_A_F_absolute_TypeIII_ANOVA.csv"
  ),
  row.names = FALSE
)


write.csv(
  anova_to_df(
    result_A_F$relative_anova,
    "A-F relative weight"
  ),
  file.path(
    statistics_dir,
    "Table_weight_A_F_relative_TypeIII_ANOVA.csv"
  ),
  row.names = FALSE
)


write.csv(
  result_A_F$effects55_df,
  file.path(
    statistics_dir,
    "Table_weight_A_F_day55_facility_effects.csv"
  ),
  row.names = FALSE
)


write.csv(
  result_A_F$a_vs_spf_df,
  file.path(
    statistics_dir,
    "Table_weight_A_F_A_vs_mean_B_F_day55.csv"
  ),
  row.names = FALSE
)


write.csv(
  result_A_F$pairwise_df,
  file.path(
    statistics_dir,
    "Table_weight_A_F_pairwise_Tukey_day55.csv"
  ),
  row.names = FALSE
)


write.csv(
  lofo_df,
  file.path(
    statistics_dir,
    "Table_weight_A_F_leave_one_SPF_out.csv"
  ),
  row.names = FALSE
)


write.csv(
  result_A_E$effects55_df,
  file.path(
    statistics_dir,
    "Table_weight_A_E_sensitivity_day55_effects.csv"
  ),
  row.names = FALSE
)


write.csv(
  rbind(
    result_A_F$a_vs_spf_df,
    result_A_E$a_vs_spf_df
  ),
  file.path(
    statistics_dir,
    "Table_weight_A_F_vs_A_E_sensitivity.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# 13. Model QC
# ------------------------------------------------------------

model_qc <- data.frame(
  analysis = c(
    "A-F primary",
    "A-F primary",
    "A-E sensitivity",
    "A-E sensitivity"
  ),
  model = rep(
    c(
      "absolute",
      "relative"
    ),
    2
  ),
  singular = c(
    result_A_F$singular_absolute,
    result_A_F$singular_relative,
    result_A_E$singular_absolute,
    result_A_E$singular_relative
  ),
  stringsAsFactors = FALSE
)


write.csv(
  model_qc,
  file.path(
    statistics_dir,
    "Table_weight_model_QC.csv"
  ),
  row.names = FALSE
)


# ------------------------------------------------------------
# 14. Save complete analysis object
# ------------------------------------------------------------

saveRDS(
  list(
    source_analysis_object =
      default_rds,
    weight_A_F =
      weight_A_F,
    weight_A_E =
      weight_A_E,
    result_A_F =
      result_A_F,
    result_A_E =
      result_A_E,
    leave_one_SPF_out =
      lofo,
    leave_one_SPF_out_table =
      lofo_df,
    figure_1B =
      figure_1B,
    figure_1C =
      figure_1C,
    model_qc =
      model_qc
  ),
  file.path(
    object_dir,
    "weight_analysis_A_F_n195_results.rds"
  ),
  compress = "xz"
)


# ------------------------------------------------------------
# 15. Full text report
# ------------------------------------------------------------

capture.output(
  list(
    sessionInfo =
      sessionInfo(),
    
    source_analysis_object =
      default_rds,
    
    A_F_absolute_model =
      summary(
        result_A_F$fit_absolute
      ),
    
    A_F_relative_model =
      summary(
        result_A_F$fit_relative
      ),
    
    A_F_absolute_TypeIII =
      result_A_F$absolute_anova,
    
    A_F_relative_TypeIII =
      result_A_F$relative_anova,
    
    A_F_day55 =
      result_A_F$effects55_df,
    
    A_F_A_vs_SPF =
      result_A_F$a_vs_spf_df,
    
    leave_one_SPF_out =
      lofo_df,
    
    A_E_A_vs_SPF_sensitivity =
      result_A_E$a_vs_spf_df,
    
    model_QC =
      model_qc
  ),
  file = file.path(
    statistics_dir,
    "weight_analysis_A_F_n195_full_report.txt"
  )
)


# ------------------------------------------------------------
# 16. FINAL SUMMARY
# ------------------------------------------------------------

cat("\n")

cat(
  "====================================================\n"
)

cat(
  "STEP 6 — A-F BODY-WEIGHT ANALYSIS — FINAL n=195\n"
)

cat(
  "====================================================\n"
)


cat(
  "\nMicrobiome samples in source object:",
  nrow(
    sample_metadata
  ),
  "\n"
)


cat(
  "\nA-F weight observations:",
  nrow(
    weight_A_F
  ),
  "\n"
)


cat(
  "A-F cages:",
  length(
    unique(
      weight_A_F$cage_id
    )
  ),
  "\n"
)


cat(
  "\nA-F absolute-weight Type III ANOVA:\n"
)

print(
  result_A_F$absolute_anova
)


cat(
  "\nA-F relative-weight Type III ANOVA:\n"
)

print(
  result_A_F$relative_anova
)


cat(
  "\nFacility-specific Tempol effects at day 55:\n"
)

print(
  result_A_F$effects55_df
)


cat(
  "\nPRIMARY A versus mean(B-F) contrast:\n"
)

print(
  result_A_F$a_vs_spf_df
)


cat(
  "\nA-E sensitivity contrast:\n"
)

print(
  result_A_E$a_vs_spf_df
)


cat(
  "\nLeave-one-SPF-facility-out sensitivity:\n"
)

print(
  lofo_df
)


cat(
  "\nModel QC:\n"
)

print(
  model_qc
)


if (
  length(
    result_A_F$convergence_messages
  ) > 0L
) {
  
  cat(
    "\nA-F convergence messages:\n"
  )
  
  print(
    result_A_F$convergence_messages
  )
}


cat(
  "\nPanels saved in:\n",
  normalizePath(
    panel_dir
  ),
  "\n",
  sep = ""
)


cat(
  "Statistics saved in:\n",
  normalizePath(
    statistics_dir
  ),
  "\n",
  sep = ""
)


cat(
  "Analysis object saved in:\n",
  normalizePath(
    object_dir
  ),
  "\n",
  sep = ""
)


cat("\n")

cat(
  "====================================================\n"
)

cat(
  "STEP 6 PASSED — FINAL n=195 WEIGHT ANALYSIS CREATED\n"
)

cat(
  "====================================================\n"
)
# ============================================================
# PUBLIC REPOSITORY ADDENDUM: validated day-62 cage endpoints
# ============================================================
if (file.exists(day62_endpoint_csv)) {
  day62_public <- read.csv(day62_endpoint_csv, stringsAsFactors = FALSE)
  req <- c("cage_id","facility","treatment","relative_weight_day62")
  if (!all(req %in% names(day62_public))) stop("day62_cage_endpoints.csv is missing required columns.")
  if (nrow(day62_public) != 36L) stop("Expected 36 rows in day62_cage_endpoints.csv.")

  # Calculate unrounded standardized day-62 endpoints directly from the
  # longitudinal physical-cage weight data. Facility C is predicted to day 62
  # with the same natural cubic spline (df = 3) used in the revision analysis.
  endpoint_rows <- lapply(unique(weight_A_F$cage_id), function(id) {
    d <- weight_A_F[weight_A_F$cage_id == id,,drop=FALSE]
    d <- d[order(d$day),,drop=FALSE]
    direct <- d[d$day == 62,,drop=FALSE]
    if (nrow(direct) >= 1L) {
      rr <- direct[nrow(direct),,drop=FALSE]
      return(data.frame(
        cage_id=id, facility=as.character(rr$facility), treatment=as.character(rr$treatment),
        absolute_weight_day62=rr$cage_mean_weight_g,
        relative_weight_day62=rr$relative_weight,
        weight_gain_g_day62=rr$cage_mean_weight_g - rr$baseline_weight_g, endpoint_source="Observed",
        stringsAsFactors=FALSE))
    }
    fit_abs <- lm(cage_mean_weight_g ~ splines::ns(day, df=3), data=d)
    fit_rel <- lm(relative_weight ~ splines::ns(day, df=3), data=d)
    pred_abs <- as.numeric(predict(fit_abs, newdata=data.frame(day=62)))
    pred_rel <- as.numeric(predict(fit_rel, newdata=data.frame(day=62)))
    data.frame(
      cage_id=id, facility=as.character(d$facility[1]), treatment=as.character(d$treatment[1]),
      absolute_weight_day62=pred_abs, relative_weight_day62=pred_rel,
      weight_gain_g_day62=pred_abs-d$baseline_weight_g[1], endpoint_source="Predicted",
      stringsAsFactors=FALSE)
  })
  day62 <- do.call(rbind, endpoint_rows)
  day62 <- day62[day62$facility %in% facility_levels & day62$treatment %in% treatment_levels,,drop=FALSE]
  if (nrow(day62) != 36L) stop("Expected 36 exact day-62 cage endpoints.")
  if (!setequal(day62$cage_id,day62_public$cage_id)) stop("Public day-62 table cage IDs do not match exact weight endpoints.")

  eff <- do.call(rbind,lapply(facility_levels,function(f){
    d <- day62[day62$facility==f,,drop=FALSE]
    c_rel <- d$relative_weight_day62[d$treatment=="Control"]
    t_rel <- d$relative_weight_day62[d$treatment=="Tempol"]
    c_gain <- d$weight_gain_g_day62[d$treatment=="Control"]
    t_gain <- d$weight_gain_g_day62[d$treatment=="Tempol"]
    control_gain <- mean(c_gain); tempol_gain <- mean(t_gain)
    data.frame(
      facility=f, control_mean=mean(c_rel), tempol_mean=mean(t_rel),
      control_minus_tempol=mean(c_rel)-mean(t_rel),
      proportional_control_gain_suppressed=(control_gain-tempol_gain)/control_gain,
      stringsAsFactors=FALSE)
  }))
  write.csv(day62,file.path(statistics_dir,"day62_cage_endpoints_exact.csv"),row.names=FALSE)
  write.csv(eff,file.path(statistics_dir,"day62_facility_effects.csv"),row.names=FALSE)
  cat("\nFinal day-62 facility effects (unrounded exact calculation):\n")
  print(eff,row.names=FALSE,digits=6)
} else {
  warning("day62_cage_endpoints.csv not present; final day-62 endpoint outputs were skipped.")
}
