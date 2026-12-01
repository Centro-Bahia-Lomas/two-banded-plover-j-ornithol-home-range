# Step 1. Season assignment, triage, and the range-residency gate.
#
#  - labels every fix with its breeding season (1 Nov - 15 Feb) -> bird-seasons
#  - keeps candidate bird-seasons (>= 30 d span AND >= 100 fixes)
#  - fits ctmm movement models (IID / OU / OUF / OUf, error = TRUE) and keeps
#    bird-seasons that are range-resident with a resolved position timescale
#    (RESIDENCY_MODE in R/config.R: published models by default, or a full model search)
#
# Writes: results/triage_table.csv, results/feb28_sensitivity_check.csv,
#         results/model_selection.csv, results/model_area_context.csv
# Cache:  cache/telemetry_candidates.rds, cache/resid_<bird-season>.rds
#         (the slow step: one ctmm.select per candidate, 03CE 2023-24 is the longest)

source("R/config.R"); source("R/functions.R")

fixes  <- read_fixes()
seas   <- assign_fix_seasons(fixes)
breeding <- dplyr::filter(seas, !is.na(season))
log_step("fixes: ", nrow(fixes), " total, ", nrow(breeding), " inside a breeding season")

# ---- Triage ---------------------------------------------------------------
triage <- build_triage_table(breeding)
readr::write_csv(triage, file.path(RESULTS_DIR, "triage_table.csv"))
candidates <- triage$bird_season[triage$candidate]
log_step("candidate bird-seasons (", length(candidates), "): ", paste(candidates, collapse = ", "))

# ---- Sensitivity: does extending the season to 28 Feb change the candidate set? ----
triage28 <- build_triage_table(
  dplyr::filter(assign_fix_seasons(fixes, PARAMS$breeding_end_day_feb_sensitivity), !is.na(season)))
sens <- dplyr::full_join(
  triage   %>% dplyr::select(bird_season, n15 = n, span15 = span_d, candidate15 = candidate),
  triage28 %>% dplyr::select(bird_season, n28 = n, span28 = span_d, candidate28 = candidate),
  by = "bird_season") %>%
  dplyr::mutate(n_diff = n28 - n15, span_diff = round(span28 - span15, 1))
readr::write_csv(sens, file.path(RESULTS_DIR, "feb28_sensitivity_check.csv"))
stopifnot("28 Feb changes the candidate set" = identical(sort(triage$bird_season[triage$candidate]),
                                                         sort(triage28$bird_season[triage28$candidate])))

# ---- Telemetry (two as.telemetry batches, see LATE_ADDED_SEASONS) ----------
pub <- if (RESIDENCY_MODE == "published") readRDS(file.path(DATA_DIR, "published_residency_fits.rds")) else NULL
tel <- cached("telemetry_candidates", function() {
  late <- intersect(candidates, LATE_ADDED_SEASONS)
  tl <- c(build_telemetry_list_by_season(breeding, setdiff(candidates, late)),
          if (length(late)) build_telemetry_list_by_season(breeding, late))
  tl <- tl[candidates]
  if (!is.null(pub)) {   # put each season in the projection its published model was fitted in
    stopifnot(all(names(tl) %in% names(pub)))
    for (bs in names(tl)) ctmm::projection(tl[[bs]]) <- pub[[bs]]$projection
  }
  tl
})

# ---- Residency gate: slowest candidates last ------------------------------
ord <- names(tel)[order(sapply(tel, nrow))]
resid <- list()
for (bs in ord) {
  resid[[bs]] <- cached(paste0("resid_", safe_name(bs)),
                        function() if (is.null(pub)) fit_residency_one(bs, tel[[bs]])
                                   else {
                                     b <- pub[[bs]]$best   # published fits carry the bird id; match the bird-season id
                                     attr(b, "info")$identity <- attr(tel[[bs]], "info")$identity
                                     summarise_residency_fit(bs, tel[[bs]], b)
                                   })
}
resid <- resid[names(tel)]

model_sel <- build_model_selection_table(resid)
readr::write_csv(model_sel, file.path(RESULTS_DIR, "model_selection.csv"))
print(as.data.frame(model_sel), digits = 4)

# fitted OU-family range area (km^2) implied by the selected model, for context
area_ctx <- purrr::map_dfr(resid, function(r) {
  smry <- summary(r$best)
  arow <- grep("area", rownames(smry$CI), value = TRUE)
  a <- smry$CI[arow[1], ]
  tibble::tibble(bird_id = r$id, area_km2_low = a[1], area_km2_est = a[2], area_km2_high = a[3])
})
readr::write_csv(area_ctx, file.path(RESULTS_DIR, "model_area_context.csv"))

writeLines(c("Range-resident bird-seasons:",
             model_sel$bird_id[model_sel$verdict == "range-resident"]),
           file.path(RESULTS_DIR, "resident_bird_seasons.txt"))
log_step("step 1 done")
