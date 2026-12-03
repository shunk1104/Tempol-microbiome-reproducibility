# Required processed inputs

This repository is designed to reproduce the analyses reported in the revised manuscript from processed data.

Place the following files in this directory before running `run_all.R`:

1. `Tempol_facility_analysis_data_ASV_A_F_n195.rds`
   - Final n=195 analysis object.
   - Must contain the 15 Original samples plus 180 A-F experimental mice.
   - The ASV table must use the final taxonomic filtering: Bacteria only, organelle-associated ASVs removed, and bacterial ASVs lacking phylum-level assignment removed (2,129 retained ASVs from 2,184 post-chimera ASVs).
   - The object must contain `sample_metadata`, `asv_counts`, `family_counts`, `family_relative_abundance`, `weight`, and `weight_cages`.

2. `day62_cage_endpoints.csv`
   - One row per physical cage (36 rows total; 3 Control and 3 Tempol cages per facility A-F).
   - Required columns: `cage_id`, `facility`, `treatment`, `relative_weight_day62`.
   - An optional `endpoint_source` column may indicate observed versus model-estimated day-62 values.

The raw 16S sequencing reads are deposited separately in SRA under accession PRJNA1526682 and are not duplicated in this repository.
