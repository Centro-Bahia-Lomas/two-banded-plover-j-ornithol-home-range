# Step 5. Is space use exclusive? Overlap between neighbouring birds.
#
# Candidate pairs: same season, contemporaneous tracking (> 0 days shared) and
# 50% core centroids within 10 km. For each season the resident bird-seasons are
# refit on a shared projection and AKDE'd together (grid-aligned). Overlap is
# reported two ways:
#   - polygon Jaccard index (intersection / union) of the 50% core and the 95%
#     range contours: answers "do cores overlap less than ranges?"
#   - ctmm::overlap() Bhattacharyya coefficient: whole-distribution similarity
#     (not level-specific: ctmm::overlap() has no UD-level argument)
# The three excursion bird-seasons enter on their excursion-excluded fixes.
#
# Reads:  cache/akde_uds.rds, cache/resid_*.rds, cache/excursion_refit_*.rds
# Writes: results/r4_all_pairs_screened.csv, results/neighbour_overlap.csv
# Cache:  cache/neighbour_group_<season>.rds

source("R/config.R"); source("R/functions.R")
PUB <- if (RESIDENCY_MODE == "published") readRDS(file.path(DATA_DIR, "published_shared_projection_fits.rds")) else NULL

breeding <- read_fixes() %>% assign_fix_seasons() %>% dplyr::filter(!is.na(season))
uds_all  <- readRDS(file.path(CACHE_DIR, "akde_uds.rds"))
tag_meta <- readr::read_csv(file.path(DATA_DIR, "tbpl_tag_metadata.csv"), show_col_types = FALSE)
nests    <- readr::read_csv(file.path(DATA_DIR, "tbpl_nests.csv"), show_col_types = FALSE)
ids_all  <- names(uds_all)

# ---- Screen all pairs -------------------------------------------------------
dr <- breeding %>% dplyr::filter(bird_season %in% ids_all) %>%
  dplyr::group_by(bird_season, season) %>%
  dplyr::summarise(start = min(timestamp), end = max(timestamp), .groups = "drop")
centroids <- lapply(uds_all, core_centroid)
pairs <- expand.grid(id1 = ids_all, id2 = ids_all, stringsAsFactors = FALSE) %>%
  dplyr::filter(id1 < id2) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    season1 = dr$season[dr$bird_season == id1], season2 = dr$season[dr$bird_season == id2],
    same_season = season1 == season2,
    overlap_days = as.numeric(difftime(min(dr$end[dr$bird_season == id1], dr$end[dr$bird_season == id2]),
                                       max(dr$start[dr$bird_season == id1], dr$start[dr$bird_season == id2]),
                                       units = "days")),
    contemporaneous = same_season & overlap_days > 0,
    centroid_dist_km = as.numeric(sf::st_distance(centroids[[id1]], centroids[[id2]])) / 1000,
    proximate = centroid_dist_km <= PARAMS$neighbour_max_centroid_km) %>%
  dplyr::ungroup()
readr::write_csv(pairs %>% dplyr::select(id1, id2, same_season, overlap_days, centroid_dist_km,
                                         contemporaneous, proximate),
                 file.path(RESULTS_DIR, "r4_all_pairs_screened.csv"))
candidates <- pairs %>% dplyr::filter(contemporaneous, proximate)
log_step(nrow(candidates), " candidate neighbour pairs of ", nrow(pairs), " screened")

# ---- Territory-scale data for the excursion bird-seasons ------------------------
territory_data <- list(); templates_terr <- list()
for (bs in PARAMS$excursion_birdseasons) {
  res <- readRDS(file.path(CACHE_DIR, paste0("excursion_refit_", safe_name(bs), ".rds")))
  territory_data[[bs]] <- res$cl$data %>% dplyr::filter(!excursion) %>% dplyr::mutate(bird_season = bs)
  templates_terr[[bs]] <- res$fit
}

# ---- One joint fit + AKDE per season group ----------------------------------------
seasons <- sort(unique(dr$season))
group_res <- list()
for (sn in seasons) {
  ids <- dr$bird_season[dr$season == sn]
  group_res[[sn]] <- cached(paste0("neighbour_group_", sn), function() {
    set.seed(42)   # RNG reset per group (fits were seen to be non-deterministic otherwise)
    log_step("season ", sn, ": ", length(ids), " bird-seasons")
    combined <- purrr::map_dfr(ids, function(id)
      if (id %in% names(territory_data)) territory_data[[id]] else dplyr::filter(breeding, bird_season == id))
    tel <- build_telemetry_list_by_season(combined, ids)
    stopifnot(length(unique(purrr::map_chr(tel, ctmm::projection))) == 1)
    # Structure-only templates: passing a full fitted object as CTMM= carries over
    # its UERE/COV/mean and put ctmm.fit() into an inconsistent state for 03CE 2024-25.
    templ <- lapply(ids, function(id) {
      old <- if (id %in% names(templates_terr)) templates_terr[[id]] else
        readRDS(file.path(CACHE_DIR, paste0("resid_", safe_name(id), ".rds")))$best
      structural_template(old)
    })
    names(templ) <- ids
    out <- joint_refit_akde(tel, templ, dt = PARAMS$akde_dt_excursion_s,
                            published = PUB$neighbour[[sn]])
    out$bhattacharyya <- ctmm::overlap(out$uds, level.UD = 0.95)
    out
  })
}

# ---- Pair table ---------------------------------------------------------------------
mate_pair <- function(id1, id2) {
  b1 <- tag_meta$band_id[tag_meta$tag_id == sub(" .*$", "", id1)]
  b2 <- tag_meta$band_id[tag_meta$tag_id == sub(" .*$", "", id2)]
  hit <- nests %>% dplyr::filter((band_id_1 == b1 & band_id_2 == b2) | (band_id_1 == b2 & band_id_2 == b1))
  if (nrow(hit) > 0) paste0("mate pair (same nest ", hit$nest_id[1], ")") else "neighbour"
}

result <- purrr::pmap_dfr(candidates, function(id1, id2, season1, overlap_days, centroid_dist_km, ...) {
  g <- group_res[[season1]]
  bh <- g$bhattacharyya
  bh_row <- tibble::tibble(bhattacharyya_est = bh$CI[id1, id2, "est"],
                           bhattacharyya_CI_low = bh$CI[id1, id2, "low"],
                           bhattacharyya_CI_high = bh$CI[id1, id2, "high"])
  p50 <- poly_overlap(contour_poly(g$uds[[id1]], 0.50), contour_poly(g$uds[[id2]], 0.50)) %>%
    dplyr::mutate(level = "50% core", .before = 1)
  p95 <- poly_overlap(contour_poly(g$uds[[id1]], 0.95), contour_poly(g$uds[[id2]], 0.95)) %>%
    dplyr::mutate(level = "95% range", .before = 1)
  dplyr::bind_rows(p50, p95) %>%
    dplyr::mutate(id1 = id1, id2 = id2, season = season1, overlap_days = overlap_days,
                  centroid_dist_km = centroid_dist_km, .before = 1) %>%
    dplyr::bind_cols(bh_row) %>%
    dplyr::mutate(relationship = mate_pair(id1, id2))
})
readr::write_csv(result, file.path(RESULTS_DIR, "neighbour_overlap.csv"))
print(as.data.frame(result[, c("id1", "id2", "level", "jaccard", "pct_of_smaller", "bhattacharyya_est", "relationship")]),
      digits = 3)
log_step("step 5 done")
