source(file.path("scripts", "00_config.R"))

close_enough <- function(x, target, tol, label) {
  if (!is.finite(x) || abs(x-target) > tol) stop(label, ": expected ", target, " ± ", tol, "; obtained ", x)
  cat("PASS:", label, "=", format(x,digits=7), "\n")
}

# Control-state cage-level Bray PERMANOVA
p <- file.path(results_dir,"global_microbiome","statistics","PERMANOVA_control_facility_CAGE_PRIMARY_Bray.csv")
assert_file(p)
d <- read.csv(p, check.names=FALSE)
row <- d[d$term %in% c("Model","facility"),,drop=FALSE][1,,drop=FALSE]
close_enough(row$R2, 0.5324427, 0.002, "Control-state cage Bray PERMANOVA R2")
close_enough(row$`Pr(>F)`, 0.0001, 0.00011, "Control-state cage Bray PERMANOVA P")

# Global cage Bray Facility x Treatment
p <- file.path(results_dir,"global_microbiome","statistics","PERMANOVA_CAGE_PRIMARY_facility_treatment_Bray.csv")
assert_file(p); d<-read.csv(p,check.names=FALSE)
for (z in list(c("facility",0.33166),c("treatment",0.20512),c("facility:treatment",0.14779))) {
  rr<-d[d$term==z[1],,drop=FALSE]
  close_enough(rr$R2, as.numeric(z[2]), 0.003, paste("Global cage Bray R2",z[1]))
}

# Response-vector estimates
p <- file.path(results_dir,"response_vector","response_vector_summary.csv")
assert_file(p); d<-read.csv(p,stringsAsFactors=FALSE)
close_enough(d$estimate[d$comparison=="A versus SPF facilities"],0.6314835,0.001,"A-vs-SPF mean cosine")
close_enough(d$estimate[d$comparison=="Among SPF facilities B-F"],0.8215520,0.001,"SPF-vs-SPF mean cosine")
close_enough(d$estimate[d$comparison=="SPF similarity minus A similarity"],0.1900685,0.001,"Cosine contrast")

# Family mixed model: no q<0.05 and minimum q ~0.0584
p <- file.path(results_dir,"family_interaction","statistics","Figure_4_family_interactions_MIXED_MODEL_PRIMARY.csv")
assert_file(p); d<-read.csv(p,stringsAsFactors=FALSE)
if (sum(d$q_value < 0.05,na.rm=TRUE) != 0L) stop("Expected zero primary family interactions at FDR q<0.05.")
close_enough(min(d$q_value,na.rm=TRUE),0.05841651,0.0001,"Minimum primary family q")
cat("PASS: zero primary family interactions at q<0.05\n")

# Control-state distinctiveness
p <- file.path(results_dir,"control_state_context","statistics","Figure_6C_A_vs_mean_B_F_inference.csv")
assert_file(p); d<-read.csv(p,stringsAsFactors=FALSE)
num <- unlist(d[vapply(d,is.numeric,logical(1))])
# Flexible check: the observed contrast should be one of the numeric cells.
if (!any(abs(num-19.5018)<0.5,na.rm=TRUE)) stop("Control-state distinctiveness contrast did not reproduce ~19.50.")
cat("PASS: Control-state distinctiveness contrast ~19.50\n")

# Reviewer alpha diversity
p <- file.path(results_dir,"alpha_diversity","alpha_diversity_cage_ANOVA.csv")
assert_file(p); d<-read.csv(p,stringsAsFactors=FALSE)
getp <- function(metric,term) d$p[d$metric==metric & d$term==term][1]
getf <- function(metric,term) d$F[d$metric==metric & d$term==term][1]
close_enough(getf("richness","facility"),9.0390,0.02,"Richness facility F")
close_enough(getp("richness","facility"),6.165e-05,2e-05,"Richness facility P")
close_enough(getp("richness","treatment"),0.30794,0.01,"Richness treatment P")
close_enough(getp("richness","facility:treatment"),0.07936,0.01,"Richness interaction P")
close_enough(getf("shannon","facility"),7.0585,0.03,"Shannon facility F")
close_enough(getp("shannon","facility"),0.000348,0.00008,"Shannon facility P")
close_enough(getp("shannon","treatment"),0.767184,0.02,"Shannon treatment P")
close_enough(getp("shannon","facility:treatment"),0.158446,0.02,"Shannon interaction P")

# Integration Aitchison sensitivities
p <- file.path(results_dir,"integration","association_tests.csv")
assert_file(p); d<-read.csv(p,stringsAsFactors=FALSE)
r1<-d[d$analysis=="Aitchison vs standardized day-62 relative-weight effect" & d$method=="Spearman",]
r2<-d[d$analysis=="Aitchison vs proportional suppression of Control weight gain" & d$method=="Spearman",]
close_enough(r1$estimate,0.0857143,0.001,"Aitchison vs relative-weight Spearman rho")
close_enough(r1$p_value,0.871743,0.03,"Aitchison vs relative-weight P")
close_enough(r2$estimate,-0.4857143,0.001,"Aitchison vs proportional suppression Spearman rho")
close_enough(r2$p_value,0.328723,0.001,"Aitchison vs proportional suppression P")

cat("\nALL KEY REGRESSION CHECKS PASSED.\n")
