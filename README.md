# Tempol microbiome reproducibility code

This repository contains the finalized analysis workflow used to reproduce the principal microbiome, body-weight, integration, figure, and key reviewer-requested analyses in the revised manuscript **Housing environment shapes the direction of gut microbiome remodeling and host response to Tempol**.

The repository intentionally contains the finalized workflow only. Exploratory, superseded, and development scripts are not included.

## Data

Raw 16S sequencing reads are available from the Sequence Read Archive under accession **PRJNA1526682**.

The analysis scripts start from the processed n=195 analysis object and the validated cage-level day-62 body-weight endpoint table. See `data/processed/README.md` for the required filenames and contents.

## Analysis unit

For microbiome analyses where cage aggregation is possible, the physical cage is the primary experimental unit. The design contains 36 experimental cages (6 facilities × 2 treatments × 3 cages), with 5 mice per cage. Mouse-level analyses are used only where explicitly described as supportive or for visualization.

## Final taxonomic filtering

The finalized analysis excludes ASVs assigned to Archaea, mitochondrial or chloroplast sequences, ASVs not assigned to Bacteria, and bacterial ASVs lacking phylum-level assignment. Of 2,184 post-chimera ASVs, 2,129 remain after taxonomic filtering.

## Run

From the repository root in R:

```r
source("run_all.R")
```

The scripts are run in a fixed order and write outputs under `results/`. At the end, `scripts/99_verify_expected_results.R` checks key reported statistics against the manuscript values using small numerical tolerances.

A successful end-to-end run finishes with:

```text
ALL KEY REGRESSION CHECKS PASSED.
All public-repository analysis scripts completed successfully.
```

This final verification message is the repository-level success criterion for reproducing the key reported results.

## Script order

- `01_validate_processed_input.R` — validates n=195 structure, cage mapping, and final 2,129-ASV input.
- `02_body_weight_analysis.R` — cage-based longitudinal body-weight analysis and Figure 1 source outputs.
- `03_global_microbiome_analysis.R` — Bray–Curtis/Aitchison community analyses, PERMANOVA/PERMDISP, Figure 2 source outputs, and Shannon analysis.
- `04_response_vector_cosine_bootstrap.R` — reconstructs the final cage-aware response-vector analysis and 20,000-bootstrap A-vs-SPF contrast.
- `05_build_figure3.R` — Figure 3 source outputs.
- `06_family_interaction_models.R` — primary cage-aware family-level mixed models (REML=TRUE) and Figure 4 source outputs.
- `07_microbiome_weight_integration.R` — Day-62 microbiome/body-weight integration plus Aitchison-magnitude sensitivity.
- `08_control_state_context.R` — Control-state compositional distinctiveness, prevalence, and family CLR contrasts.
- `09_reviewer_alpha_diversity.R` — cage-level observed ASV richness and Shannon diversity by facility and treatment.
- `99_verify_expected_results.R` — regression checks against key values reported in the revision.

## Reproducibility notes

- Random resampling steps use seed 20260818.
- Response-vector bootstrap uses 20,000 iterations.
- PERMANOVA/PERMDISP use 9,999 permutations in the underlying final analysis scripts.
- Family-level treatment-response filtering uses prevalence ≥10% and mean relative abundance ≥0.001% in the Original + A-F analysis set.
- Control-state family contrasts use prevalence ≥10% in Control samples and at least 10 total reads.
- ASV-level Aitchison analyses use prevalence ≥10% in the relevant analysis set.


## Expected non-fatal package messages

R may report that a package such as `lme4` or `emmeans` was built under a slightly different R minor version. These messages do not indicate an analysis failure. For archival reproducibility, record the R and package versions used for the public release (for example with `sessionInfo()`).
