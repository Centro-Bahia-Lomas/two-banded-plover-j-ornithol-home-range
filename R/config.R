# Configuration: packages, paths, parameters, helpers.
# Every script starts with source("R/config.R") and must be run from the
# repository root (the folder containing data/ and R/).

stopifnot("Run scripts from the repository root (the folder that contains data/ and R/)." =
            dir.exists("data") && dir.exists("R"))
suppressPackageStartupMessages({
  library(tidyverse)
  library(lubridate)
  library(ctmm)
  library(sf)
})
set.seed(42)
options(stringsAsFactors = FALSE)

DATA_DIR    <- "data"
# The GPS fixes, tag metadata, biometrics and nest records are NOT in the public repository
# (restricted-access Zenodo record, see README). Put the four tbpl_*.csv files in data/.
.needed <- file.path(DATA_DIR, c("tbpl_gps_fixes.csv", "tbpl_tag_metadata.csv",
                                 "tbpl_biometrics.csv", "tbpl_nests.csv"))
if (!all(file.exists(.needed)))
  stop("Missing data files: ", paste(basename(.needed[!file.exists(.needed)]), collapse = ", "),
       ".\nThe tracking data are available on request (restricted-access Zenodo record linked in README.md). ",
       "Download the four tbpl_*.csv files into data/ and rerun.", call. = FALSE)
RESULTS_DIR <- "results"    # tables and text written by the analysis
CACHE_DIR   <- "cache"      # fitted ctmm objects (large, not tracked by git)
FIG_DIR     <- "figures"
for (d in c(RESULTS_DIR, CACHE_DIR, FIG_DIR)) dir.create(d, showWarnings = FALSE)

# Number of cores for ctmm.select(). ctmm fits are memory hungry: on a laptop
# with 8 GB RAM keep this at 1 or 2. Override with  Sys.setenv(TBPL_CORES = 4)
CORES <- as.integer(Sys.getenv("TBPL_CORES", unset = "2"))

# Range-residency models (step 1).
#  "published" (default): use the movement models selected for the paper
#     (data/published_residency_fits.rds) with the map projection they were fitted in.
#     Reproduces the paper exactly and takes minutes.
#  "search": rerun full ctmm.select model selection (about 5 h on 8 GB RAM). Models close to
#     the residency threshold (03CB 2023-24, 04BB 2023-24, 03CE 2024-25) can flip between
#     runs because ctmm.select is sensitive to the map projection and optimiser path.
# The analysis was run in two telemetry batches: the first nine bird-seasons, then the two
# second-season tracks added later. ctmm builds the map projection and the GPS error classes
# per as.telemetry() call, so the batches are kept to reproduce the published fits.
LATE_ADDED_SEASONS <- c("03CE 2024-25", "03CF 2024-25")
RESIDENCY_MODE <- Sys.getenv("TBPL_RESIDENCY", unset = "published")
stopifnot(RESIDENCY_MODE %in% c("published", "search"))

UTM19S <- 32719   # geometry and area work in UTM zone 19S (EPSG:32719)

# ---- Analysis parameters (all choices made in the paper) -------------------
PARAMS <- list(
  breeding_start = "1 November",
  breeding_end_day_feb = 15,            # breeding season ends 15 February
  breeding_end_day_feb_sensitivity = 28,
  candidate_min_span_d = 30,            # candidate bird-season: >= 30 d ...
  candidate_min_n = 100,                # ... and >= 100 fixes
  excursion_threshold_km = 4,           # distance from own 50% core centroid
  excursion_sensitivity_km = c(3, 4, 5),
  excursion_birdseasons = c("03CE 2023-24", "03CE 2024-25", "0A7A 2024-25"),
  akde_dt_excursion_s = 60,             # explicit FFT grid step (see 03_excursions.R)
  neighbour_max_centroid_km = 10,       # pairs screened for overlap: cores within 10 km
  fidelity_birds = c("03CE", "03CF")    # birds tracked in two consecutive seasons
)

# ---- Helpers ---------------------------------------------------------------
log_step <- function(...) {
  cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
  flush.console()
}

#' Run expr_fn() once and cache the result in cache/<name>.rds.
#' Delete the file (or the whole cache/ folder) to force a refit.
cached <- function(name, expr_fn) {
  f <- file.path(CACHE_DIR, paste0(name, ".rds"))
  if (file.exists(f)) { log_step("cache hit: ", name); return(readRDS(f)) }
  t0 <- Sys.time()
  x <- expr_fn()
  saveRDS(x, f)
  log_step("computed + cached: ", name, " (",
           round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
  x
}

safe_name <- function(x) gsub("[^A-Za-z0-9_-]+", "_", x)
