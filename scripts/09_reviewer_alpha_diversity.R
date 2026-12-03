source(file.path("scripts", "00_config.R"))
step7_rds <- file.path(results_dir, "global_microbiome", "objects", "global_microbiome_A_F_n195_results.rds")
assert_file(step7_rds, "Global microbiome results object")
r <- readRDS(step7_rds)

meta <- r$metadata
counts <- as.matrix(r$asv_counts)
meta$sample_id <- as.character(meta$sample_id)
meta$facility <- as.character(meta$facility)
meta$treatment <- as.character(meta$treatment)
meta$cage_id <- as.character(meta$cage_id)

keep <- meta$facility %in% facility_levels & meta$treatment %in% treatment_levels
m <- meta[keep,,drop=FALSE]
x <- counts[m$sample_id,,drop=FALSE]
if (ncol(x) != 2129L) stop("Expected final 2,129-ASV table.")

if (!requireNamespace("vegan", quietly=TRUE)) stop("Install package: vegan")
alpha_mouse <- data.frame(
  sample_id=m$sample_id, cage_id=m$cage_id, facility=m$facility, treatment=m$treatment,
  richness=rowSums(x>0), shannon=vegan::diversity(x,index="shannon"), stringsAsFactors=FALSE
)
alpha_cage <- aggregate(cbind(richness, shannon) ~ cage_id + facility + treatment, alpha_mouse, mean)
if (nrow(alpha_cage) != 36L) stop("Expected 36 cage-level observations.")
alpha_cage$facility <- factor(alpha_cage$facility, levels=facility_levels)
alpha_cage$treatment <- factor(alpha_cage$treatment, levels=treatment_levels)
fit_r <- lm(richness ~ facility*treatment, alpha_cage)
fit_s <- lm(shannon ~ facility*treatment, alpha_cage)
ar <- anova(fit_r); as <- anova(fit_s)

anova_df <- function(a, metric) {
  d <- as.data.frame(a); d$term <- rownames(d); rownames(d)<-NULL
  data.frame(metric=metric, term=d$term, df=d$Df, sum_sq=d$`Sum Sq`, mean_sq=d$`Mean Sq`, F=d$`F value`, p=d$`Pr(>F)`, check.names=FALSE)
}
summary_table <- do.call(rbind, lapply(split(alpha_cage, interaction(alpha_cage$facility, alpha_cage$treatment, drop=TRUE)), function(d) data.frame(
  facility=as.character(d$facility[1]), treatment=as.character(d$treatment[1]), n_cages=nrow(d),
  richness_mean=mean(d$richness), richness_sd=sd(d$richness), shannon_mean=mean(d$shannon), shannon_sd=sd(d$shannon)
)))
rownames(summary_table)<-NULL

out <- file.path(results_dir,"alpha_diversity"); dir.create(out,recursive=TRUE,showWarnings=FALSE)
write.csv(alpha_mouse,file.path(out,"alpha_diversity_mouse_level.csv"),row.names=FALSE)
write.csv(alpha_cage,file.path(out,"alpha_diversity_cage_level.csv"),row.names=FALSE)
write.csv(summary_table,file.path(out,"alpha_diversity_facility_treatment_summary.csv"),row.names=FALSE)
write.csv(rbind(anova_df(ar,"richness"),anova_df(as,"shannon")),file.path(out,"alpha_diversity_cage_ANOVA.csv"),row.names=FALSE)
cat("Richness cage ANOVA:\n"); print(ar)
cat("\nShannon cage ANOVA:\n"); print(as)
