# Analysis functions. Sourced by the numbered scripts.

# ---------------------------------------------------------------------------
# Data input and season assignment
# ---------------------------------------------------------------------------

#' Read the cleaned GPS fixes in Movebank vocabulary (what ctmm::as.telemetry expects)
read_fixes <- function(path = file.path(DATA_DIR, "tbpl_gps_fixes.csv")) {
  # timestamp is read as text and parsed explicitly as UTC (never let read_csv guess)
  readr::read_csv(path, show_col_types = FALSE, progress = FALSE,
                  col_types = readr::cols(tag_id = "c", timestamp = "c", .default = "d")) %>%
    dplyr::transmute(
      individual.local.identifier = tag_id,
      timestamp = lubridate::ymd_hms(timestamp, tz = "UTC"),
      location.long = longitude, location.lat = latitude,
      height = altitude_m, HDOP = HDOP, VDOP = VDOP   # ctmm::as.telemetry uses all three for its error model
    ) %>%
    dplyr::arrange(individual.local.identifier, timestamp)
}

season_label <- function(start_year) {
  sprintf("%d-%s", start_year, formatC((start_year + 1) %% 100, width = 2, flag = "0"))
}

#' Label each fix with its austral breeding season (1 Nov - 15 Feb), NA otherwise.
#' A season is named by the two calendar years it spans, e.g. "2023-24".
#' The unit of analysis is the bird-season ("03CE 2023-24").
assign_fix_seasons <- function(data, breeding_end_day = PARAMS$breeding_end_day_feb) {
  data %>%
    dplyr::mutate(
      .mon = lubridate::month(timestamp), .day = lubridate::day(timestamp),
      .yr = lubridate::year(timestamp),
      season_start_year = dplyr::case_when(
        .mon %in% c(11, 12) ~ .yr,
        .mon == 1 ~ .yr - 1L,
        .mon == 2 & .day <= breeding_end_day ~ .yr - 1L,
        TRUE ~ NA_integer_),
      season = dplyr::if_else(is.na(season_start_year), NA_character_, season_label(season_start_year)),
      bird_season = dplyr::if_else(is.na(season), NA_character_,
                                   paste(individual.local.identifier, season))
    ) %>%
    dplyr::select(-.mon, -.day, -.yr)
}

# ---------------------------------------------------------------------------
# Triage: which bird-seasons are long enough to model
# ---------------------------------------------------------------------------
build_triage_table <- function(breeding, min_span_d = PARAMS$candidate_min_span_d,
                               min_n = PARAMS$candidate_min_n) {
  breeding %>%
    dplyr::rename(bird_id = individual.local.identifier) %>%
    dplyr::arrange(bird_id, season, timestamp) %>%
    dplyr::group_by(bird_id, season, bird_season) %>%
    dplyr::summarise(
      n = dplyr::n(),
      span_d = as.numeric(difftime(max(timestamp), min(timestamp), units = "days")),
      median_interval_min = { iv <- as.numeric(diff(timestamp), units = "mins")
                              if (length(iv) == 0) NA_real_ else stats::median(iv) },
      lat_extent_km = geosphere::distGeo(c(mean(range(location.long)), min(location.lat)),
                                         c(mean(range(location.long)), max(location.lat))) / 1000,
      lon_extent_km = geosphere::distGeo(c(min(location.long), mean(range(location.lat))),
                                         c(max(location.long), mean(range(location.lat)))) / 1000,
      diag_extent_km = geosphere::distGeo(c(min(location.long), min(location.lat)),
                                          c(max(location.long), max(location.lat))) / 1000,
      HDOP_median = stats::median(HDOP, na.rm = TRUE),
      .groups = "drop") %>%
    dplyr::mutate(candidate = span_d >= min_span_d & n >= min_n) %>%
    dplyr::arrange(dplyr::desc(candidate), dplyr::desc(span_d))
}

# ---------------------------------------------------------------------------
# Telemetry objects
# ---------------------------------------------------------------------------

#' ctmm telemetry list keyed by bird-season. as.telemetry() chooses one
#' azimuthal projection for everything passed in a single call, so bird-seasons
#' that must be compared (overlap) are built together in one call.
build_telemetry_list_by_season <- function(breeding, bird_seasons) {
  sub <- breeding %>%
    dplyr::filter(bird_season %in% bird_seasons) %>%
    dplyr::mutate(individual.local.identifier = bird_season) %>%
    as.data.frame()
  tel <- ctmm::as.telemetry(sub, timezone = "UTC", projection = NULL, mark.rm = TRUE)
  if (inherits(tel, "telemetry")) tel <- list(tel)
  ids <- purrr::map_chr(tel, ~ .x@info$identity)
  names(tel) <- ids
  tel[bird_seasons[bird_seasons %in% ids]]
}

# ---------------------------------------------------------------------------
# Range-residency gate: ctmm.select over IID / OU / OUF / OUf, error = TRUE
# (location error estimated jointly from HDOP; no stationary-tag calibration)
# ---------------------------------------------------------------------------
summarise_residency_fit <- function(id, t, best, fits = list(best), vg = NULL) {
  smry <- summary(best)
  tau_row <- grep("\\((days|hours|minutes|seconds)\\)", rownames(smry$CI), value = TRUE)
  tau_est <- tau_low <- tau_high <- NA_real_
  if (length(tau_row) >= 1) {
    r <- smry$CI[tau_row[1], ]
    unit <- sub(".*\\((days|hours|minutes|seconds)\\).*", "\\1", tau_row[1])
    mult <- c(days = 1, hours = 1/24, minutes = 1/1440, seconds = 1/86400)[unit]
    tau_low <- r[1] * mult; tau_est <- r[2] * mult; tau_high <- r[3] * mult
  }
  list(id = id, n = nrow(t),
       span_d = as.numeric(difftime(max(t$timestamp), min(t$timestamp), units = "days")),
       variogram = vg, fits = fits, best = best, model_name = smry$name,
       tau_p_est = tau_est, tau_p_low = tau_low, tau_p_high = tau_high)
}

#' Mode "search": full model selection (slow, and near-threshold choices can
#' vary with the map projection, optimiser path and ctmm version).
fit_residency_one <- function(id, t, cores = CORES) {
  log_step("residency fit (model search): ", id, " (n=", nrow(t), ")")
  vg <- ctmm::variogram(t)
  guess <- ctmm::ctmm.guess(t, CTMM = ctmm::ctmm(error = TRUE), interactive = FALSE)
  fits <- ctmm::ctmm.select(t, guess, verbose = TRUE, cores = cores)
  if (inherits(fits, "ctmm")) fits <- list(fits)
  summarise_residency_fit(id, t, fits[[1]], fits, vg)
}

#' Mode "published": refit the model structure selected in the paper
#' (data/published_residency_models.csv) to these data. Fast, and reproduces
#' the paper's selections exactly.
fit_residency_published <- function(id, t, published) {
  row <- published[published$bird_season == id, ]
  stopifnot(nrow(row) == 1)
  log_step("residency fit (published model structure): ", id, " (n=", nrow(t), ")")
  tau <- if (is.na(row$tau_velocity_s)) row$tau_position_s else c(row$tau_position_s, row$tau_velocity_s)
  template <- ctmm::ctmm(tau = tau, isotropic = row$isotropic, error = TRUE)
  guess <- ctmm::ctmm.guess(t, CTMM = template, interactive = FALSE)
  best <- ctmm::ctmm.fit(t, guess)
  summarise_residency_fit(id, t, best, list(best), ctmm::variogram(t))
}

is_range_resident_model <- function(model_name) {
  grepl("OUF|OUf|^OU anisotropic|^OU$|Ornstein", model_name, ignore.case = TRUE) &&
    !grepl("^IID", model_name, ignore.case = TRUE)
}

#' Range-resident iff an OU-family model is selected AND tau_position is
#' resolved: estimate < span/3 and CI upper/estimate < 10.
build_model_selection_table <- function(residency_results) {
  purrr::map_dfr(residency_results, function(r) {
    resident_model <- is_range_resident_model(r$model_name)
    tau_resolved <- !is.na(r$tau_p_est) && is.finite(r$tau_p_high) &&
      (r$tau_p_est < r$span_d / 3) && (r$tau_p_high / r$tau_p_est < 10)
    tibble::tibble(
      bird_id = r$id, n = r$n, span_d = round(r$span_d, 1),
      selected_model = r$model_name,
      tau_p_days = round(r$tau_p_est, 3), tau_p_CI_low = round(r$tau_p_low, 3),
      tau_p_CI_high = round(r$tau_p_high, 3),
      resident_model_selected = resident_model, tau_resolved = tau_resolved,
      verdict = dplyr::if_else(resident_model & tau_resolved, "range-resident", "not range-resident"))
  })
}

# ---------------------------------------------------------------------------
# AKDE
# ---------------------------------------------------------------------------
#' 50% and 95% areas (ha) with CI and DOF[area]
extract_akde_areas <- function(id, ud) {
  purrr::map_dfr(c(0.50, 0.95), function(lvl) {
    s <- summary(ud, level.UD = lvl, units = FALSE)
    a <- s$CI["area (square meters)", ]
    tibble::tibble(bird_id = id, level = lvl, area_ha_low = a[1] / 1e4,
                   area_ha_est = a[2] / 1e4, area_ha_high = a[3] / 1e4,
                   DOF_area = s$DOF["area"])
  })
}

#' One season per bird for population inference (highest DOF[area] wins), so
#' no individual is counted twice in meta().
select_meta_season_per_bird <- function(area_tbl, level.UD = 0.95) {
  area_tbl %>%
    dplyr::filter(level == level.UD) %>%
    dplyr::mutate(bird = sub(" .*$", "", bird_id)) %>%
    dplyr::group_by(bird) %>%
    dplyr::slice_max(DOF_area, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::select(bird, bird_season_used = bird_id, DOF_area)
}

# ---------------------------------------------------------------------------
# Exploratory covariate model (sex + body mass), one season per bird
# ---------------------------------------------------------------------------
build_covariate_data <- function(area_meta, tag_meta, biometrics, level.UD = 0.95) {
  d <- area_meta %>%
    dplyr::filter(level == level.UD) %>%
    dplyr::mutate(log_ha95 = log(area_ha_est),
                  se_log = (log(area_ha_high) - log(area_ha_low)) / (2 * 1.96)) %>%
    dplyr::left_join(tag_meta %>% dplyr::select(bird_id = tag_id, Sex = sex), by = "bird_id") %>%
    dplyr::left_join(biometrics %>% dplyr::select(bird_id = tag_id, mass_g, sex_biometric),
                     by = "bird_id")
  mismatch <- d %>% dplyr::filter(!is.na(sex_biometric), Sex != sex_biometric)
  if (nrow(mismatch) > 0)
    warning("Sex differs between tag metadata and biometrics for: ",
            paste(mismatch$bird_id, collapse = ", "))
  d
}

fit_hr_covariate_model <- function(cov_data) {
  stats::lm(log_ha95 ~ Sex + scale(mass_g), data = cov_data, weights = 1 / se_log^2)
}

# ---------------------------------------------------------------------------
# Excursions
# ---------------------------------------------------------------------------

#' Distance (m) of every breeding fix from the bird-season's own 50% core centroid
fix_distances_from_core <- function(breeding, ud, bird_season) {
  ud50 <- ctmm::as.sf(ud, level.UD = 0.50)
  ud50 <- ud50[grepl(" est$", ud50$name), ]
  ud50 <- sf::st_transform(ud50, UTM19S)
  centroid <- sf::st_centroid(sf::st_union(ud50))
  fixes <- breeding %>% dplyr::filter(bird_season == !!bird_season)
  fixes_sf <- sf::st_as_sf(fixes, coords = c("location.long", "location.lat"), crs = 4326) %>%
    sf::st_transform(UTM19S)
  fixes$dist_from_core_m <- as.numeric(sf::st_distance(fixes_sf, centroid))
  list(fixes = fixes, centroid = centroid)
}

#' Classify fixes beyond threshold_m as excursion fixes and summarise the bouts
classify_excursions <- function(fixes_with_dist, threshold_m) {
  d <- fixes_with_dist %>%
    dplyr::arrange(timestamp) %>%
    dplyr::mutate(excursion = dist_from_core_m > threshold_m)
  rl <- rle(d$excursion)
  d$run_id <- rep(seq_along(rl$lengths), rl$lengths)
  bouts <- d %>%
    dplyr::filter(excursion) %>%
    dplyr::group_by(run_id) %>%
    dplyr::summarise(start = min(timestamp), end = max(timestamp), n_fixes = dplyr::n(),
                     duration_h = as.numeric(difftime(max(timestamp), min(timestamp), units = "hours")),
                     max_dist_km = max(dist_from_core_m) / 1000, .groups = "drop")
  list(data = d, bouts = bouts, n_excursion_fixes = sum(d$excursion), n_total = nrow(d))
}

excursion_sensitivity <- function(fixes_with_dist, thresholds_km = PARAMS$excursion_sensitivity_km) {
  purrr::map_dfr(thresholds_km, function(th) {
    cl <- classify_excursions(fixes_with_dist, th * 1000)
    tibble::tibble(threshold_km = th, n_excursion_fixes = cl$n_excursion_fixes,
                   pct_excursion = 100 * cl$n_excursion_fixes / cl$n_total,
                   n_bouts = nrow(cl$bouts), total_excursion_h = sum(cl$bouts$duration_h))
  })
}

#' Refit the movement model and AKDE on a bird-season's non-excursion fixes.
#'
#' dt = 60 s is passed to akde(): one rare ~6 s fix pair among otherwise
#' minutes-to-hours sampling makes ctmm's automatic grid step pathologically
#' fine (see ?bandwidth), which made the first attempt run for hours.
#' published_fit: skip the refit and use the model fitted for the paper (these refits
#' sit near a parameter boundary, so a fresh ctmm.fit can land in a different optimum).
refit_without_excursions <- function(no_exc_fixes, bs, old_fit, dt = PARAMS$akde_dt_excursion_s,
                                     published_fit = NULL) {
  sub <- no_exc_fixes %>%
    dplyr::mutate(individual.local.identifier = bs) %>% as.data.frame()
  tel <- ctmm::as.telemetry(sub, timezone = "UTC", mark.rm = TRUE)
  if (!is.null(published_fit)) {
    fit <- published_fit       # model fitted for the paper (same data, same projection)
  } else {
    guess <- tryCatch(ctmm::ctmm.guess(tel, CTMM = old_fit, interactive = FALSE),
                      error = function(e) {
                        message("ctmm.guess with full template failed (", conditionMessage(e),
                                "); using structural-only template")
                        ctmm::ctmm.guess(tel, CTMM = structural_template(old_fit), interactive = FALSE)
                      })
    fit <- ctmm::ctmm.fit(tel, guess)
  }
  ud <- ctmm::akde(tel, fit, weights = TRUE, dt = dt)
  list(tel = tel, fit = fit, ud = ud)
}

#' Structure-only ctmm template (tau, isotropy, error class), without the fitted
#' parameters. Passing a full fitted object as CTMM= can put ctmm.fit() into an
#' inconsistent state for boundary-adjacent fits when refitting on a new projection.
structural_template <- function(fit) {
  ctmm::ctmm(tau = fit$tau, isotropic = fit$isotropic, error = TRUE)
}

#' Distance-to-core table for every resident bird-season, and the dip-test summary
build_all_distance_distributions <- function(breeding, uds) {
  purrr::imap_dfr(uds, function(ud, bs) {
    fd <- fix_distances_from_core(breeding, ud, bs)
    fd$fixes %>% dplyr::select(bird_season, dist_from_core_m) %>%
      dplyr::mutate(dist_from_core_km = dist_from_core_m / 1000)
  })
}

summarise_threshold_specificity <- function(dist_tbl) {
  dist_tbl %>%
    dplyr::group_by(bird_season) %>%
    dplyr::group_modify(function(d, key) {
      dip <- diptest::dip.test(d$dist_from_core_km)
      tibble::tibble(n = nrow(d), max_dist_km = max(d$dist_from_core_km),
                     pct_gt3 = 100 * mean(d$dist_from_core_km > 3),
                     pct_gt4 = 100 * mean(d$dist_from_core_km > 4),
                     pct_gt5 = 100 * mean(d$dist_from_core_km > 5),
                     dip_statistic = unname(dip$statistic), dip_p = dip$p.value,
                     bimodal = dip$p.value < 0.05)
    }) %>%
    dplyr::ungroup() %>%
    # Practical criterion, distinct from the n-sensitive dip test: a genuine
    # excursion cluster has non-trivial mass (> 10%) beyond 4 km AND a maximum
    # distance well beyond the threshold (> 6 km).
    dplyr::mutate(
      genuine_long_range_excursion = pct_gt4 > 10 & max_dist_km > 6,
      note = dplyr::case_when(
        genuine_long_range_excursion ~ "distant, well-separated second mode -- true excursion",
        bird_season == "049A 2023-24" ~ "statistically bimodal but capped ~2.5-4.8km (close-range substructure) -- not a distant excursion",
        bimodal & pct_gt4 < 5 ~ "dip test significant (large-n sensitivity) but negligible mass beyond threshold -- close-range substructure only, not an excursion",
        TRUE ~ "unimodal / no meaningful tail"))
}

# ---------------------------------------------------------------------------
# Fidelity and overlap
# ---------------------------------------------------------------------------

#' 50% core centroid (UTM 19S point) of a UD
core_centroid <- function(ud, level = 0.50) {
  s <- ctmm::as.sf(ud, level.UD = level)
  s <- s[grepl(" est$", s$name), ]
  sf::st_transform(sf::st_centroid(sf::st_union(s)), UTM19S)
}

#' Union polygon of a UD's point-estimate contour at `level`, in UTM 19S
contour_poly <- function(ud, level) {
  s <- ctmm::as.sf(ud, level.UD = level)
  s <- s[grepl(" est$", s$name), ]
  sf::st_transform(sf::st_union(s), UTM19S)
}

#' Polygon overlap: Jaccard (intersection / union) and % of the smaller polygon
poly_overlap <- function(polyA, polyB) {
  areaA <- as.numeric(sf::st_area(polyA)); areaB <- as.numeric(sf::st_area(polyB))
  inter <- tryCatch(sf::st_intersection(polyA, polyB), error = function(e) sf::st_sfc())
  area_inter <- if (length(inter) == 0 || sf::st_is_empty(inter)[1]) 0 else as.numeric(sf::st_area(inter))
  tibble::tibble(area1_ha = areaA / 1e4, area2_ha = areaB / 1e4, intersection_ha = area_inter / 1e4,
                 jaccard = area_inter / (areaA + areaB - area_inter),
                 pct_of_smaller = 100 * area_inter / min(areaA, areaB))
}

#' Great-circle distances (m) between consecutive nest records of one individual
nest_fidelity_distance <- function(nests, band_id) {
  sub <- nests %>%
    dplyr::filter(band_id_1 == band_id | band_id_2 == band_id) %>%
    dplyr::arrange(date)
  if (nrow(sub) < 2) return(NULL)
  purrr::map_dfr(2:nrow(sub), function(i) {
    tibble::tibble(nest_pair = paste(sub$nest_id[i - 1], "->", sub$nest_id[i]),
                   nest_distance_m = geosphere::distHaversine(
                     c(sub$longitude[i - 1], sub$latitude[i - 1]),
                     c(sub$longitude[i], sub$latitude[i])))
  })
}

#' Refit bird-seasons on a shared projection and run AKDE on them together
#' (grid-aligned, as ctmm::overlap requires).
#'
#' Each refit is seeded from the season's own selected model class via
#' ctmm.guess(CTMM = template) + ctmm.fit: far cheaper than a new ctmm.select.
#' templates: named list of ctmm objects (full fits or structural templates).
#' published: optional named list of the fits used in the paper (data/published_shared_projection_fits.rds);
#' when given, no refit is done. These refits sit near a parameter boundary, so a fresh
#' ctmm.fit can land in a different optimum and shift the overlap estimates.
joint_refit_akde <- function(tel, templates, dt = NULL, weights = TRUE, published = NULL) {
  fits <- list()
  if (!is.null(published)) {
    stopifnot(all(names(tel) %in% names(published)))
    fits <- published[names(tel)]
  }
  for (id in setdiff(names(tel), names(fits))) {
    log_step("  refit on shared projection: ", id)
    fit_with <- function(template) {
      guess <- ctmm::ctmm.guess(tel[[id]], CTMM = template, interactive = FALSE)
      ctmm::ctmm.fit(tel[[id]], guess)
    }
    fits[[id]] <- tryCatch(fit_with(templates[[id]]), error = function(e) {
      message("  full template failed for ", id, " (", conditionMessage(e),
              "); retrying with structural-only template")
      fit_with(structural_template(templates[[id]]))
    })
  }
  log_step("  akde (grid-aligned) on ", length(tel), " bird-seasons")
  uds <- if (is.null(dt)) ctmm::akde(tel[names(fits)], fits, weights = weights)
         else ctmm::akde(tel[names(fits)], fits, weights = weights, dt = dt)
  names(uds) <- names(fits)
  list(tel = tel, fits = fits, uds = uds)
}
