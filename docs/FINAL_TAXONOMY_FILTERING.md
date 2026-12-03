# Final ASV taxonomic filtering

The revised manuscript uses the following final ASV filtering rule after taxonomy assignment:

```r
phylum_assigned <- !is.na(taxonomy_df$Phylum) & trimws(taxonomy_df$Phylum) != ""

keep_primary_bacterial <-
  taxonomy_df$domain_class == "Bacteria" &
  !taxonomy_df$organelle_flag &
  phylum_assigned
```

Counts in the revised analysis:

- Post-chimera ASVs: 2,184
- Chloroplast-associated ASVs removed: 1
- Archaeal ASVs: 0
- Mitochondrial ASVs: 0
- Non-bacterial or kingdom-unassigned ASVs removed: 16
- Bacterial ASVs lacking phylum-level assignment removed: 38
- Final retained ASVs: 2,129

The processed analysis object supplied to this repository is required to contain exactly these 2,129 ASVs. `01_validate_processed_input.R` stops if this condition is not met.
