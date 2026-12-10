source(file.path("scripts", "00_config.R"))
assert_file(processed_rds, "Processed n=195 analysis object")

x <- readRDS(processed_rds)
required <- c("sample_metadata", "asv_counts", "family_counts", "family_relative_abundance", "weight", "weight_cages")
missing <- setdiff(required, names(x))
if (length(missing)) stop("Processed object is missing: ", paste(missing, collapse = ", "))

meta <- x$sample_metadata
asv <- as.matrix(x$asv_counts)
if (nrow(meta) != 195L) stop("Expected 195 samples; found ", nrow(meta))
if (nrow(asv) != 195L) stop("Expected 195 ASV-count rows; found ", nrow(asv))
if (ncol(asv) != 2129L) stop(
  "Expected 2,129 ASVs after final taxonomic filtering; found ", ncol(asv),
  ". Rebuild the processed object after removing phylum-unassigned bacterial ASVs."
)

meta$facility <- as.character(meta$facility)
meta$treatment <- as.character(meta$treatment)
meta$sample_id <- as.character(meta$sample_id)
if (!"cage_id" %in% names(meta)) stop("Processed public analysis object must contain the confirmed `cage_id` field.")
meta$cage_id <- as.character(meta$cage_id)

exp <- meta[meta$facility %in% LETTERS[1:6] & meta$treatment %in% c("Control", "Tempol"), ]
if (nrow(exp) != 180L) stop("Expected 180 A-F experimental mice; found ", nrow(exp))
cs <- table(exp$cage_id)
if (length(cs) != 36L || any(cs != 5L)) stop("Expected 36 physical cages with exactly 5 mice/cage.")
cg <- unique(exp[c("cage_id", "facility", "treatment")])
tab <- with(cg, table(facility, treatment))
if (!all(dim(tab) == c(6,2)) || any(tab != 3L)) stop("Expected 3 cages per Facility x Treatment group.")


# Cross-taxonomic consistency
for (rank in c("family", "genus")) {

  counts <- as.matrix(x[[paste0(rank, "_counts")]])
  ra <- as.matrix(x[[paste0(rank, "_relative_abundance")]])

  stopifnot(
    !anyDuplicated(rownames(counts)),
    setequal(rownames(counts), rownames(asv))
  )

  counts <- counts[rownames(asv), , drop = FALSE]

  stopifnot(
    all(rowSums(counts) == rowSums(asv)),
    identical(dimnames(ra), dimnames(x[[paste0(rank, "_counts")]]))
  )

  ra <- ra[rownames(asv), , drop = FALSE]
  expected_ra <- sweep(counts, 1, rowSums(counts), "/")

  stopifnot(
    max(abs(ra - expected_ra)) < 1e-10
  )
}

cat("ASV, family and genus count consistency passed.\\n")

cat("Processed-input validation passed.\n")
cat("Samples: 195\nExperimental mice: 180\nCages: 36 (5 mice/cage)\nFinal ASVs: 2129\n")
