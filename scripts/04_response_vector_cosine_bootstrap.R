source(file.path("scripts", "00_config.R"))

required_packages <- c("vegan")
missing <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required package(s): ", paste(missing, collapse = ", "))

step7_rds <- file.path(results_dir, "global_microbiome", "objects", "global_microbiome_A_F_n195_results.rds")
assert_file(step7_rds, "Global microbiome results object")
r <- readRDS(step7_rds)

meta <- r$metadata
counts <- as.matrix(r$family_counts)
ra <- as.matrix(r$family_relative_abundance)
meta$sample_id <- as.character(meta$sample_id)
meta$facility <- as.character(meta$facility)
meta$treatment <- as.character(meta$treatment)
meta$cage_id <- as.character(meta$cage_id)

# Final Figure 3/4 family filter: Original + A-F, prevalence >=10%, mean RA >=0.001%.
filter_ids <- meta$sample_id[meta$facility %in% c("O", facility_levels)]
prev <- colMeans(counts[filter_ids,,drop=FALSE] > 0)
mean_ra <- colMeans(ra[filter_ids,,drop=FALSE])
family_filter <- prev >= 0.10 & mean_ra >= 0.00001
if (sum(family_filter) < 2L) stop("Too few families passed the final response-vector filter.")

exp_meta <- meta[meta$facility %in% facility_levels & meta$treatment %in% treatment_levels,,drop=FALSE]
if (nrow(exp_meta) != 180L) stop("Expected 180 experimental mice.")
if (length(table(exp_meta$cage_id)) != 36L || any(table(exp_meta$cage_id) != 5L)) stop("Invalid cage structure.")

clr_transform <- function(x, pseudocount=0.5) {
  z <- log(x + pseudocount)
  sweep(z, 1, rowMeans(z), "-")
}
cosine <- function(a,b) {
  den <- sqrt(sum(a*a))*sqrt(sum(b*b))
  if (!is.finite(den) || den == 0) return(NA_real_)
  sum(a*b)/den
}

mouse_clr <- clr_transform(counts[exp_meta$sample_id, family_filter, drop=FALSE], 0.5)
cage_ids <- unique(exp_meta$cage_id)
cage_clr <- do.call(rbind, lapply(cage_ids, function(cid) {
  ids <- exp_meta$sample_id[exp_meta$cage_id == cid]
  colMeans(mouse_clr[ids,,drop=FALSE])
}))
rownames(cage_clr) <- cage_ids
cage_meta <- exp_meta[match(cage_ids, exp_meta$cage_id), c("cage_id","facility","treatment")]
rownames(cage_meta) <- cage_meta$cage_id

make_vectors <- function(cclr, cmeta) {
  out <- matrix(NA_real_, nrow=6, ncol=ncol(cclr), dimnames=list(facility_levels, colnames(cclr)))
  for (f in facility_levels) {
    cc <- rownames(cmeta)[cmeta$facility==f & cmeta$treatment=="Control"]
    tt <- rownames(cmeta)[cmeta$facility==f & cmeta$treatment=="Tempol"]
    out[f,] <- colMeans(cclr[tt,,drop=FALSE]) - colMeans(cclr[cc,,drop=FALSE])
  }
  out
}
make_cosine <- function(v) {
  m <- diag(1, 6); rownames(m)<-colnames(m)<-facility_levels
  for (i in 1:5) for (j in (i+1):6) m[i,j] <- m[j,i] <- cosine(v[i,],v[j,])
  m
}
summarize_cos <- function(m) {
  a <- mean(m["A", c("B","C","D","E","F")])
  spf <- m[c("B","C","D","E","F"),c("B","C","D","E","F")]
  spf <- mean(spf[upper.tri(spf)])
  c(A_SPF=a, SPF_SPF=spf, difference=spf-a)
}

response_vectors <- make_vectors(cage_clr, cage_meta)
cosine_matrix <- make_cosine(response_vectors)
obs <- summarize_cos(cosine_matrix)

B <- 20000L
set.seed(analysis_seed)
boot <- matrix(NA_real_, B, 3, dimnames=list(NULL, names(obs)))
for (b in seq_len(B)) {
  boot_clr <- matrix(NA_real_, nrow=0, ncol=ncol(cage_clr))
  boot_meta <- data.frame(cage_id=character(), facility=character(), treatment=character())
  for (f in facility_levels) for (tr in treatment_levels) {
    rows <- which(cage_meta$facility==f & cage_meta$treatment==tr)
    pick <- sample(rows, 3L, replace=TRUE)
    block <- cage_clr[pick,,drop=FALSE]
    ids <- paste0(f,"_",tr,"_",seq_len(3L))
    rownames(block) <- ids
    boot_clr <- rbind(boot_clr, block)
    boot_meta <- rbind(boot_meta, data.frame(cage_id=ids, facility=f, treatment=tr, stringsAsFactors=FALSE))
  }
  rownames(boot_meta) <- boot_meta$cage_id
  boot[b,] <- summarize_cos(make_cosine(make_vectors(boot_clr, boot_meta)))
}

ci <- apply(boot, 2, quantile, probs=c(.025,.975), na.rm=TRUE)
# Two-sided bootstrap sign test for the positive SPF-minus-A contrast.
p_two <- 2 * min(mean(boot[,"difference"] <= 0), mean(boot[,"difference"] >= 0))
p_two <- min(1, p_two)

summary <- data.frame(
  comparison=c("A versus SPF facilities","Among SPF facilities B-F","SPF similarity minus A similarity"),
  estimate=unname(obs[c("A_SPF","SPF_SPF","difference")]),
  lower_95=unname(ci[1,c("A_SPF","SPF_SPF","difference")]),
  upper_95=unname(ci[2,c("A_SPF","SPF_SPF","difference")]),
  bootstrap_p_two_sided=c(NA,NA,p_two),
  stringsAsFactors=FALSE
)

out_dir <- file.path(results_dir, "response_vector")
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
write.csv(summary, file.path(out_dir,"response_vector_summary.csv"), row.names=FALSE)
write.csv(cosine_matrix, file.path(out_dir,"response_vector_cosine_matrix.csv"))
saveRDS(list(
  family_filter=family_filter,
  response_vectors=response_vectors,
  cosine_matrix=cosine_matrix,
  summary=summary,
  bootstrap=boot
), file.path(out_dir,"final_cosine_bootstrap_results.rds"), compress="xz")

cat("Response-vector analysis complete. Families:", sum(family_filter), "\n")
print(summary)
