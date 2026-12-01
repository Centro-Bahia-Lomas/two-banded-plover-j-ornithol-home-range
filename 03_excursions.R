# Step 3. Excursions.
#
#  (a) Is the distance-to-core distribution bimodal only in the excursion birds?
#      Distance of every fix from its bird-season's own 50% core centroid,
#      Hartigan's dip test, and the practical criterion (> 10% of fixes beyond
#      4 km AND maximum distance > 6 km).
#  (b) For the bird-seasons with a genuine excursion mode (03CE 2023-24,
#      03CE 2024-25, 0A7A 2024-25): classify fixes > 4 km from the core as
#      excursions, refit the movement model and AKDE without them, and compare areas.
#
# Reads:  cache/akde_uds.rds, cache/resid_*.rds (steps 1-2)
# Writes: results/distance_to_core_raw.csv, results/threshold_specificity.csv,
#         results/excursions.csv, results/excursion_sensitivity.csv,
#         results/excursion_bouts.csv, results/excursion_area_decomposition.csv
# Cache:  cache/excursion_refit_<bird-season>.rds

source("R/config.R"); source("R/functions.R")

breeding <- read_fixes() %>% assign_fix_seasons() %>% dplyr::filter(!is.na(season))
uds <- readRDS(file.path(CACHE_DIR, "akde_uds.rds"))

# ---- (a) specificity of the threshold --------------------------------------
dist_tbl <- build_all_distance_distributions(breeding, uds)
readr::write_csv(dist_tbl, file.path(RESULTS_DIR, "distance_to_core_raw.csv"))
spec <- summarise_threshold_specificity(dist_tbl)
readr::write_csv(spec, file.path(RESULTS_DIR, "threshold_specificity.csv"))
print(as.data.frame(spec[, c("bird_season", "max_dist_km", "pct_gt4", "dip_p", "genuine_long_range_excursion")]),
      digits = 4)
flagged <- spec$bird_season[spec$genuine_long_range_excursion]
stopifnot("Excursion bird-seasons differ from PARAMS$excursion_birdseasons" =
            setequal(flagged, PARAMS$excursion_birdseasons))

# ---- (b) decomposition ------------------------------------------------------
summ <- list(); sens <- list(); bouts <- list(); areas <- list()
for (bs in PARAMS$excursion_birdseasons) {
  log_step("=== ", bs, " ===")
  fd <- fix_distances_from_core(breeding, uds[[bs]], bs)
  cl <- classify_excursions(fd$fixes, PARAMS$excursion_threshold_km * 1000)
  sens[[bs]]  <- excursion_sensitivity(fd$fixes) %>% dplyr::mutate(bird_season = bs, .before = 1)
  bouts[[bs]] <- cl$bouts %>% dplyr::mutate(bird_season = bs, .before = 1)
  summ[[bs]]  <- tibble::tibble(
    bird_season = bs, threshold_km = PARAMS$excursion_threshold_km,
    n_total_fixes = cl$n_total, n_excursion_fixes = cl$n_excursion_fixes,
    pct_excursion = 100 * cl$n_excursion_fixes / cl$n_total,
    n_bouts = nrow(cl$bouts), total_excursion_h = sum(cl$bouts$duration_h))

  old_fit <- readRDS(file.path(CACHE_DIR, paste0("resid_", safe_name(bs), ".rds")))$best
  res <- cached(paste0("excursion_refit_", safe_name(bs)), function() {
    pf <- if (RESIDENCY_MODE == "published") readRDS(file.path(DATA_DIR, "published_excursion_fits.rds"))[[bs]]
    out <- refit_without_excursions(dplyr::filter(cl$data, !excursion), bs, old_fit, published_fit = pf)
    out$cl <- cl
    out
  })
  areas[[bs]] <- dplyr::bind_rows(
    extract_akde_areas(paste0(bs, " (with excursions)"), uds[[bs]]),
    extract_akde_areas(paste0(bs, " (without excursions)"), res$ud))
}
readr::write_csv(dplyr::bind_rows(summ),  file.path(RESULTS_DIR, "excursions.csv"))
readr::write_csv(dplyr::bind_rows(sens),  file.path(RESULTS_DIR, "excursion_sensitivity.csv"))
readr::write_csv(dplyr::bind_rows(bouts), file.path(RESULTS_DIR, "excursion_bouts.csv"))
area_tbl <- dplyr::bind_rows(areas)
readr::write_csv(area_tbl, file.path(RESULTS_DIR, "excursion_area_decomposition.csv"))
print(as.data.frame(area_tbl), digits = 4)
log_step("step 3 done")
