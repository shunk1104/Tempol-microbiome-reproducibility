source(file.path("scripts", "00_config.R"))
assert_file(day62_endpoint_csv, "Validated day-62 cage endpoint table")

bray_path <- file.path(results_dir,"figure3","statistics","Figure_3B_final_Bray_shifts.csv")
rv_path <- file.path(results_dir,"response_vector","final_cosine_bootstrap_results.rds")
assert_file(bray_path,"Figure 3 Bray remodeling table")
assert_file(rv_path,"Response-vector results object")

bray <- read.csv(bray_path, stringsAsFactors=FALSE)
rv <- readRDS(rv_path)
# The submission-facing CSV contains rounded relative-weight endpoints.
# Use it only as a design/provenance check; calculate the final weight metrics
# from the unrounded longitudinal cage-level weight data in the processed RDS.
day62_public <- read.csv(day62_endpoint_csv, stringsAsFactors=FALSE)
req <- c("cage_id","facility","treatment","relative_weight_day62")
if (!all(req %in% names(day62_public))) stop("day62 endpoint table is missing required columns.")
if (nrow(day62_public) != 36L) stop("Expected 36 rows in the public day-62 endpoint table.")

analysis_data <- readRDS(processed_rds)
weight <- analysis_data$weight
weight <- weight[weight$facility %in% facility_levels & weight$treatment %in% treatment_levels,,drop=FALSE]

# Derive baseline-based quantities explicitly from the longitudinal
# physical-cage table so this script does not depend on transient objects
# created by the body-weight script.
weight$cage_id <- as.character(weight$cage_id)
weight$facility <- as.character(weight$facility)
weight$treatment <- as.character(weight$treatment)
weight <- weight[order(weight$cage_id, weight$day),,drop=FALSE]
baseline <- weight[weight$day == 0, c("cage_id","cage_mean_weight_g"), drop=FALSE]
if (anyDuplicated(baseline$cage_id)) stop("More than one day-0 value per cage in weight table.")
baseline_by_cage <- setNames(baseline$cage_mean_weight_g, baseline$cage_id)
weight$baseline_weight_g <- unname(baseline_by_cage[weight$cage_id])
if (anyNA(weight$baseline_weight_g)) stop("At least one cage lacks a day-0 baseline weight.")
weight$relative_weight <- weight$cage_mean_weight_g / weight$baseline_weight_g

# Derive standardized day-62 endpoints exactly as in the final body-weight analysis:
# direct observation where available; otherwise (Facility C) predict day 62 from
# that cage's longitudinal trajectory with a natural cubic spline (df = 3).
endpoint_rows <- lapply(unique(weight$cage_id), function(id) {
  d <- weight[weight$cage_id == id,,drop=FALSE]
  d <- d[order(d$day),,drop=FALSE]
  direct <- d[d$day == 62,,drop=FALSE]
  if (nrow(direct) >= 1L) {
    rr <- direct[nrow(direct),,drop=FALSE]
    return(data.frame(
      cage_id=id, facility=as.character(rr$facility), treatment=as.character(rr$treatment),
      absolute_weight_day62=rr$cage_mean_weight_g,
      relative_weight_day62=rr$relative_weight,
      weight_gain_g_day62=rr$cage_mean_weight_g - rr$baseline_weight_g,
      endpoint_source="Observed", stringsAsFactors=FALSE))
  }
  fit_abs <- lm(cage_mean_weight_g ~ splines::ns(day, df=3), data=d)
  fit_rel <- lm(relative_weight ~ splines::ns(day, df=3), data=d)
  pred_abs <- as.numeric(predict(fit_abs, newdata=data.frame(day=62)))
  pred_rel <- as.numeric(predict(fit_rel, newdata=data.frame(day=62)))
  data.frame(
    cage_id=id, facility=as.character(d$facility[1]), treatment=as.character(d$treatment[1]),
    absolute_weight_day62=pred_abs, relative_weight_day62=pred_rel,
    weight_gain_g_day62=pred_abs-d$baseline_weight_g[1],
    endpoint_source="Predicted", stringsAsFactors=FALSE)
})
day62 <- do.call(rbind, endpoint_rows)
if (nrow(day62) != 36L) stop("Expected 36 exact day-62 cage endpoints.")

# Confirm that the rounded public table identifies the same physical cages.
if (!setequal(day62$cage_id, day62_public$cage_id)) stop("Public day-62 table cage IDs do not match the processed weight data.")

effects <- do.call(rbind,lapply(facility_levels,function(f){
  d <- day62[day62$facility==f & day62$treatment %in% treatment_levels,,drop=FALSE]
  c_rel <- d$relative_weight_day62[d$treatment=="Control"]
  t_rel <- d$relative_weight_day62[d$treatment=="Tempol"]
  c_gain <- d$weight_gain_g_day62[d$treatment=="Control"]
  t_gain <- d$weight_gain_g_day62[d$treatment=="Tempol"]
  if (length(c_rel)!=3L || length(t_rel)!=3L || length(c_gain)!=3L || length(t_gain)!=3L)
    stop("Expected 3 Control and 3 Tempol cages in ",f)
  control_gain <- mean(c_gain)
  tempol_gain <- mean(t_gain)
  data.frame(
    facility=f,
    weight_effect_day62=mean(c_rel)-mean(t_rel),
    proportional_suppression=(control_gain-tempol_gain)/control_gain,
    stringsAsFactors=FALSE)
}))

if (!all(c("facility","estimate") %in% names(bray))) stop("Unexpected Figure 3 Bray table columns.")
bray2 <- bray[,c("facility","estimate")]; names(bray2)[2] <- "bray_remodeling_magnitude"
ait <- data.frame(facility=rownames(rv$response_vectors),
                  aitchison_remodeling_magnitude=sqrt(rowSums(rv$response_vectors^2)),
                  stringsAsFactors=FALSE)
int <- Reduce(function(x,y) merge(x,y,by="facility",all=FALSE), list(effects,bray2,ait))
int <- int[match(facility_levels,int$facility),]

sp_bray <- cor.test(int$bray_remodeling_magnitude,int$weight_effect_day62,method="spearman",exact=FALSE)
pe_bray <- cor.test(int$bray_remodeling_magnitude,int$weight_effect_day62,method="pearson")
sp_ait_rel <- cor.test(int$aitchison_remodeling_magnitude,int$weight_effect_day62,method="spearman",exact=FALSE)
sp_ait_prop <- cor.test(int$aitchison_remodeling_magnitude,int$proportional_suppression,method="spearman",exact=FALSE)

lofo <- do.call(rbind,lapply(facility_levels,function(dropf){
 d<-int[int$facility!=dropf,]
 s<-cor.test(d$bray_remodeling_magnitude,d$weight_effect_day62,method="spearman",exact=FALSE)
 p<-cor.test(d$bray_remodeling_magnitude,d$weight_effect_day62,method="pearson")
 data.frame(omitted_facility=dropf,n=nrow(d),spearman_rho=unname(s$estimate),spearman_p=s$p.value,pearson_r=unname(p$estimate),pearson_p=p$p.value)
}))

tests <- data.frame(
 analysis=c("Bray vs standardized day-62 relative-weight effect","Bray vs standardized day-62 relative-weight effect","Aitchison vs standardized day-62 relative-weight effect","Aitchison vs proportional suppression of Control weight gain"),
 method=c("Spearman","Pearson","Spearman","Spearman"),
 estimate=c(unname(sp_bray$estimate),unname(pe_bray$estimate),unname(sp_ait_rel$estimate),unname(sp_ait_prop$estimate)),
 p_value=c(sp_bray$p.value,pe_bray$p.value,sp_ait_rel$p.value,sp_ait_prop$p.value),
 stringsAsFactors=FALSE)

out<-file.path(results_dir,"integration"); dir.create(out,recursive=TRUE,showWarnings=FALSE)
write.csv(int,file.path(out,"facility_level_integration_day62.csv"),row.names=FALSE)
write.csv(tests,file.path(out,"association_tests.csv"),row.names=FALSE)
write.csv(lofo,file.path(out,"leave_one_facility_out_Bray.csv"),row.names=FALSE)
cat("Integration tests:\n"); print(tests,row.names=FALSE,digits=5)
