# Data dictionary

All files are UTF-8 CSV. They are the *analysis-ready* versions of the raw tag
downloads and field workbook: cleaning steps are documented in
`../data_prep/make_analysis_data.R` (the raw files are not distributed).

## `tbpl_gps_fixes.csv` (22,220 fixes, 19 tags)
One row per cleaned GPS fix from Druid Technologies Nano GPS-VHF tags (UHF download
during site visits, not GSM).

| column | meaning |
|---|---|
| `tag_id` | tag code (links to `tbpl_tag_metadata.csv`) |
| `timestamp` | fix time, UTC, ISO 8601 |
| `longitude`, `latitude` | WGS84 decimal degrees |
| `altitude_m` | GPS altitude (m), passed to ctmm as `height` |
| `HDOP` | horizontal dilution of precision (location error channel used by ctmm) |
| `VDOP` | vertical dilution of precision (100 = no 3D fix; ctmm treats these as a separate error class) |

Cleaning applied before release: fill-value rows removed (lon/lat = 200; HDOP missing,
<= 0 or -99999.9); fixes outside lat -56 to -50, lon -72 to -66 removed; duplicate fix
times within a tag removed (first kept); 20 of 22,240 raw rows dropped in total. A small
number of raw timestamps were stored as Unix epoch seconds and were converted.

## `tbpl_tag_metadata.csv` (29 tags)
`tag_id`, `band_id` (ring code), `sex` (plumage-based), `age`, `site` (capture sub-site),
`breeding_stage` at deployment, `deployment_date`.
Only 19 of the 29 deployed tags yielded downloaded data.

## `tbpl_biometrics.csv`
`tag_id`, `capture_date`, `mass_g` (body mass at capture), `sex_biometric` (sex code from
the ringing workbook; agrees with `tbpl_tag_metadata.csv` for all analysed birds).

## `tbpl_nests.csv`
Nest records of tracked birds: `nest_id`, `date`, `band_id_1`, `band_id_2` (the two
attending adults when both were identified), `latitude`, `longitude`. Used for the
between-year nest-to-nest distance and to label the mate pair.

## Model files (`published_*.rds`)

Fitted ctmm movement models used in the paper (R objects, read with `readRDS()`), shipped so that
boundary-case fits are reproducible. See the main README, section "Published models".
