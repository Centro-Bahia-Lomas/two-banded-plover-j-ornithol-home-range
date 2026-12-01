# Step 4. Between-year site fidelity for the two birds tracked in two
# consecutive seasons (03CE and 03CF).
#
#  - overlap of the two seasons' UDs (Bhattacharyya coefficient, ctmm::overlap),
#    after refitting both seasons on a shared projection and running AKDE on
#    them together so the UD grids are aligned
#  - the same overlap at territory scale for 03CE (excursion fixes removed)
#  - distance between the bird's two nests (nest records) and between 50% core centroids
#
# Reads:  cache/telemetry_candidates.rds-era objects via the fixes, cache/resid_*.rds,
#         cache/excursion_refit_03CE_*.rds (steps 1 and 3)
# Writes: results/fidelity.csv
# Cache:  cache/fidelity_<bird>.rds, cache/fidelity_territory_03CE.rds

source("R/config.R"); source("R/functions.R")
PUB <- if (RESIDENCY_MODE == "published") readRDS(file.path(DATA_DIR, "published_shared_projection_fits.rds")) else NULL

breeding <- read_fixes() %>% assign_fix_seasons() %>% dplyr::filter(!is.na(season))
tag_meta <- readr::read_csv(file.path(DATA_DIR, "tbpl_tag_metadata.csv"), show_col_types = FALSE)
nests    <- readr::read_csv(file.path(DATA_DIR, "tbpl_nests.csv"), show_col_types = FALSE)

pair_stat <- function(ov, s) {   # est / low / high of the (s[1], s[2]) overlap
  c(est = ov$CI[s[1], s[2], "est"], low = ov$CI[s[1], s[2], "low"], high = ov$CI[s[1], s[2], "high"])
}
centroid_dist_m <- function(uds, s) as.numeric(sf::st_distance(core_centroid(uds[[s[1]]]), core_centroid(uds[[s[2]]])))

uds_season <- readRDS(file.path(CACHE_DIR, "akde_uds.rds"))   # per-season whole-season UDs from step 2
rows <- list()
for (bird in PARAMS$fidelity_birds) {
  seasons <- paste(bird, c("2023-24", "2024-25"))
  log_step("=== fidelity: ", bird, " ===")

  # whole-season UDs (excursions included), grid-aligned
  fid <- cached(paste0("fidelity_", bird), function() {
    tel <- build_telemetry_list_by_season(breeding, seasons)
    stopifnot(length(unique(purrr::map_chr(tel, ctmm::projection))) == 1)
    templates <- lapply(seasons, function(s) readRDS(file.path(CACHE_DIR, paste0("resid_", safe_name(s), ".rds")))$best)
    names(templates) <- seasons
    out <- joint_refit_akde(tel, templates, published = PUB$fidelity[[bird]])
    out$overlap <- ctmm::overlap(out$uds)
    out
  })
  inc <- pair_stat(fid$overlap, seasons)

  # territory scale (excursion fixes removed), only for birds with excursion bird-seasons
  terr <- rep(NA_real_, 3); names(terr) <- c("est", "low", "high")
  terr_centroid_m <- NA_real_; note <- NA_character_
  if (all(seasons %in% PARAMS$excursion_birdseasons)) {
    tr <- cached(paste0("fidelity_territory_", bird), function() {
      res <- lapply(seasons, function(s) readRDS(file.path(CACHE_DIR, paste0("excursion_refit_", safe_name(s), ".rds"))))
      names(res) <- seasons
      combined <- dplyr::bind_rows(lapply(seasons, function(s)
        res[[s]]$cl$data %>% dplyr::filter(!excursion) %>% dplyr::mutate(bird_season = s)))
      tel <- build_telemetry_list_by_season(combined, seasons)
      stopifnot(length(unique(purrr::map_chr(tel, ctmm::projection))) == 1)
      out <- joint_refit_akde(tel, lapply(res, `[[`, "fit"), dt = PARAMS$akde_dt_excursion_s,
                              published = PUB$territory_03CE)
      out$overlap <- ctmm::overlap(out$uds)
      out
    })
    terr <- pair_stat(tr$overlap, seasons)
    terr_centroid_m <- centroid_dist_m(tr$uds, seasons)
    note <- "recomputed on excursion-excluded (territory-scale) AKDEs, jointly fit + grid-aligned"
  } else {
    note <- "no excursion decomposition (dip-test screen found no genuine long-range excursion mode); whole-season value only"
  }

  # nest-to-nest distance across years, from the nest records
  band <- tag_meta$band_id[tag_meta$tag_id == bird]
  nd <- nest_fidelity_distance(nests, band)

  rows[[bird]] <- tibble::tibble(
    bird = bird, season_pair = paste(seasons[1], "vs", seasons[2]),
    overlap_est = inc["est"], overlap_CI_low = inc["low"], overlap_CI_high = inc["high"],
    nest_distance_m = if (is.null(nd)) NA_real_ else nd$nest_distance_m[1],
    overlap_territory_est = terr["est"], overlap_territory_CI_low = terr["low"],
    overlap_territory_CI_high = terr["high"],
    core_centroid_distance_whole_season_m = centroid_dist_m(uds_season, seasons),
    core_centroid_distance_territory_m = terr_centroid_m,
    territory_scale_note = note)
}
fidelity <- dplyr::bind_rows(rows)
readr::write_csv(fidelity, file.path(RESULTS_DIR, "fidelity.csv"))
print(as.data.frame(fidelity), digits = 4)
log_step("step 4 done")
