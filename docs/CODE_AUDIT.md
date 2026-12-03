# Public-code audit

## Included

The public repository contains only the finalized processed-data analysis workflow and the key reviewer-requested analyses.

## Excluded

The following development material is intentionally excluded because it is exploratory, superseded, or contains obsolete analysis assumptions:

- `TEMPOL_REVISION_SINGLE_MASTER_PIPELINE*.R`
- superseded A-E-only analysis scripts
- the old naive mouse-level primary Figure 4 script
- the old day-55 Figure 5 integration script
- exploratory Lactobacillaceae-only scripts
- backup/duplicate scripts

## Corrections made for public release

1. All personal absolute paths were removed and replaced by repository-relative paths.
2. Interactive `file.choose()` fallbacks were removed.
3. The public input validator requires the confirmed `cage_id` field and a 36-cage × 5-mice design.
4. The public input validator requires the final 2,129-ASV table after removal of phylum-unassigned bacterial ASVs.
5. The missing final cage-aware response-vector cosine bootstrap analysis was reconstructed in `04_response_vector_cosine_bootstrap.R` using the finalized 29-family filter, mouse CLR -> cage-mean CLR -> facility response vectors, and 20,000 cage-level bootstrap iterations.
6. Day-62 microbiome/body-weight integration no longer depends on the exploratory Lactobacillaceae directory or the superseded day-55 Figure 5 table.
7. Reviewer-requested cage-level observed ASV richness and Shannon analyses are implemented directly from the final ASV table.
8. `99_verify_expected_results.R` provides regression checks against the key numerical results reported in the revision.

## Static validation performed in the ChatGPT working environment

- No remaining `~/Documents/...` paths.
- No remaining `file.choose()` calls.
- No obsolete `CAGE_UNCERTAINTY` or “sample-level primary” text.
- Delimiter/string-balance scan passed for every `.R` file in the repository.

## Execution limitation of this audit environment

The ChatGPT working container used to assemble this repository does not have an R runtime (`Rscript` is unavailable), and the final processed n=195 RDS/day-62 endpoint input files are not present in the connected file library. Therefore a full numerical execution could not be performed inside this environment. The repository includes `RUN_ME.command` and `99_verify_expected_results.R` specifically so the complete run can be executed on the analysis Mac and automatically checked against the manuscript values.
