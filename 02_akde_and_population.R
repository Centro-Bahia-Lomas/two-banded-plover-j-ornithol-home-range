# Step 2. Weighted AKDE for every range-resident bird-season, population mean
# 95% range (ctmm::meta) and the exploratory sex + body-mass model.
#
# Reads:  cache/telemetry_candidates.rds, cache/resid_*.rds  (from step 1)
# Writes: results/homerange_areas.csv, results/meta_season_selection.csv,
#         results/meta_summary.txt, results/covariate_data.csv,
#         results/covariate_model_summary.txt, figures/meta_forest.png

source("R/config.R"); source("R/functions.R")

tel <- readRDS(file.path(CACHE_DIR, "telemetry_candidates.rds"))
model_sel <- readr::read_csv(file.path(RESULTS_DIR, "model_selection.csv"), show_col_types = FALSE)
residents <- model_sel$bird_id[model_sel$verdict == "range-resident"]
log_step("range-resident bird-seasons (", length(residents), "): ", paste(residents, collapse = ", "))

uds <- list(); rows <- list()
for (bs in residents) {
  fit <- readRDS(file.path(CACHE_DIR, paste0("resid_", safe_name(bs), ".rds")))$best
  uds[[bs]] <- cached(paste0("akde_", safe_name(bs)), function() {
    log_step("AKDE: ", bs, " (n=", nrow(tel[[bs]]), ")")
    ctmm::akde(tel[[bs]], fit, weights = TRUE)
  })
  rows[[bs]] <- extract_akde_areas(bs, uds[[bs]])
}
areas <- dplyr::bind_rows(rows) %>% dplyr::mutate(low_DOF_flag = DOF_area < 4)
readr::write_csv(areas, file.path(RESULTS_DIR, "homerange_areas.csv"))
saveRDS(uds, file.path(CACHE_DIR, "akde_uds.rds"))
print(as.data.frame(areas), digits = 4)

# ---- Population inference: ONE season per bird (highest DOF[area]) ----------
sel <- select_meta_season_per_bird(areas)
readr::write_csv(sel, file.path(RESULTS_DIR, "meta_season_selection.csv"))
uds_meta <- uds[sel$bird_season_used]; names(uds_meta) <- sel$bird
png(file.path(FIG_DIR, "meta_forest.png"), width = 8, height = 6, units = "in", res = 300)
meta_out <- ctmm::meta(uds_meta, variable = "area", level.UD = 0.95,
                       plot = TRUE, verbose = TRUE, sort = TRUE)
dev.off()
saveRDS(meta_out, file.path(CACHE_DIR, "meta_result.rds"))
capture.output(print(meta_out), file = file.path(RESULTS_DIR, "meta_summary.txt"))
print(meta_out)

# ---- Exploratory covariate model (n = 8 birds, 2 males: descriptive only) ------
tag_meta <- readr::read_csv(file.path(DATA_DIR, "tbpl_tag_metadata.csv"), show_col_types = FALSE)
bio      <- readr::read_csv(file.path(DATA_DIR, "tbpl_biometrics.csv"), show_col_types = FALSE)
areas_meta <- areas %>%
  dplyr::filter(bird_id %in% sel$bird_season_used) %>%
  dplyr::mutate(bird_id = sub(" .*$", "", bird_id))
cov_data <- build_covariate_data(areas_meta, tag_meta, bio)
readr::write_csv(cov_data, file.path(RESULTS_DIR, "covariate_data.csv"))
cov_fit <- fit_hr_covariate_model(cov_data)
sink(file.path(RESULTS_DIR, "covariate_model_summary.txt"))
cat("Exploratory model: log(ha95) ~ Sex + scale(mass_g), weights = 1/se_log^2\n")
cat("One season per bird (highest DOF[area]). n = 8 birds, only 2 males, and 04BB has\n")
cat("DOF[area] < 4 (low precision). This model cannot support inference.\n\n")
print(summary(cov_fit))
sink()
print(summary(cov_fit))
log_step("step 2 done")
