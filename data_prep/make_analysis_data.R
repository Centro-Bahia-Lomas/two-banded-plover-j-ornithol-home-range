# Provenance script: raw tag downloads + field workbook -> the analysis-ready
# files in data/. NOT needed to reproduce the results (the cleaned files are
# already in data/); it is included so the cleaning is auditable.
#
# Requires the raw files, which are not distributed here:
#   <raw_dir>/<TAG>_GPS_<ddmmyy>_TBPL.csv   (one per Druid Nano GPS-VHF tag)
#   <raw_dir>/TBPL_Metadata.csv
#   <raw_dir>/Datos anillamiento Bahia Lomas Nov 2023-2026.xlsx
#
# Usage: Rscript data_prep/make_analysis_data.R /path/to/raw_dir

suppressPackageStartupMessages({ library(tidyverse); library(lubridate); library(readxl) })
Sys.setlocale("LC_CTYPE", "en_US.UTF-8")

args    <- commandArgs(trailingOnly = TRUE)
raw_dir <- if (length(args) >= 1) args[1] else "data_raw"
out_dir <- "data"
BBOX <- list(lat = c(-56, -50), lon = c(-72, -66))

# ---- GPS fixes ------------------------------------------------------------
# "Collecting time" is the fix time (UTC). It is usually ISO 8601, but ~30 rows
# across 11 files store it as a Unix epoch (seconds): legitimate fixes, parsed
# by fallback. HorAccuracy/VerAccuracy are fill values (-99999.9) throughout,
# so HDOP and VDOP are the error channels (ctmm reads both, plus altitude as height).
parse_collecting_time <- function(x) {
  iso <- suppressWarnings(ymd_hms(x, tz = "UTC"))
  eps <- suppressWarnings(as.numeric(x))
  epoch <- as.POSIXct(eps, origin = "1970-01-01", tz = "UTC")
  if_else(is.na(iso) & !is.na(eps), epoch, iso)
}

read_clean_tbpl <- function(path) {
  tag <- strsplit(basename(path), "_")[[1]][1]
  raw <- read_csv(path, show_col_types = FALSE, progress = FALSE)
  d <- raw %>%
    transmute(tag_id = tag, timestamp = parse_collecting_time(`Collecting time`),
              longitude = Longitude, latitude = Latitude, altitude_m = Altitude,
              HDOP = HDOP, VDOP = VDOP) %>%
    filter(!(longitude == 200 | latitude == 200),            # fill-value junk
           !is.na(HDOP), HDOP > 0, HDOP != -99999.9,
           !is.na(timestamp), !is.na(longitude), !is.na(latitude),
           between(latitude, BBOX$lat[1], BBOX$lat[2]),
           between(longitude, BBOX$lon[1], BBOX$lon[2])) %>%
    arrange(timestamp) %>%
    distinct(timestamp, .keep_all = TRUE)                    # duplicate fix times
  attr(d, "n_raw") <- nrow(raw)
  d
}

files <- list.files(raw_dir, pattern = "_GPS_.*_TBPL\\.csv$", full.names = TRUE)
stopifnot(length(files) > 0)
res <- map(files, read_clean_tbpl)
fixes <- bind_rows(res) %>%
  arrange(tag_id, timestamp) %>%
  mutate(timestamp = format(timestamp, "%Y-%m-%dT%H:%M:%SZ"))
write_csv(fixes, file.path(out_dir, "tbpl_gps_fixes.csv"))
message("fixes: ", nrow(fixes), " rows, ", n_distinct(fixes$tag_id), " tags (",
        sum(map_int(res, ~ attr(.x, "n_raw"))), " raw rows)")

# ---- Tag / bird metadata --------------------------------------------------
meta <- read_delim(file.path(raw_dir, "TBPL_Metadata.csv"), delim = ";",
                   show_col_types = FALSE) %>%
  transmute(tag_id = TagID, band_id = BirdID, sex = Sex, age = Age,
            site = Population, breeding_stage = BreedingStage,
            deployment_date = format(dmy(DeploymentDate)))
write_csv(meta, file.path(out_dir, "tbpl_tag_metadata.csv"))

# ---- Biometrics (body mass, sex code) -------------------------------------
xl <- list.files(raw_dir, pattern = "^Datos anillamiento.*xlsx$", full.names = TRUE)
stopifnot(length(xl) == 1)
bio <- read_excel(xl, sheet = 1) %>%
  filter(especie == "Anarhynchus falklandicus", cod_disp %in% meta$tag_id) %>%
  transmute(tag_id = cod_disp, capture_date = format(as.Date(fecha)), mass_g = peso,
            sex_biometric = case_when(sexo == "1" ~ "Male", sexo == "2" ~ "Female",
                                      TRUE ~ NA_character_))
write_csv(bio, file.path(out_dir, "tbpl_biometrics.csv"))

# ---- Nest records for tracked birds ---------------------------------------
nests <- read_excel(xl, sheet = "Nidos") %>%
  filter(ad_1 %in% meta$band_id | ad_2 %in% meta$band_id) %>%
  transmute(nest_id = id, date = format(as.Date(fecha)), band_id_1 = ad_1,
            band_id_2 = ad_2, latitude = lat, longitude = long)
write_csv(nests, file.path(out_dir, "tbpl_nests.csv"))
message("metadata: ", nrow(meta), "; biometrics: ", nrow(bio), "; nests: ", nrow(nests))
