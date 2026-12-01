# Two-banded Plover breeding-season home ranges, Bahía Lomas, Chile

Code, fitted models and results for

> Sandvig EM, Saldanha S, Contreras G, Galdames P, Giovinazzi L, Norambuena HV (in press).
> Compact breeding ranges, occasional long-distance excursions and evidence of between-year
> site fidelity in the Two-banded Plover (*Anarhynchus falklandicus*). *Journal of Ornithology*.

Code and data: https://github.com/Centro-Bahia-Lomas/two-banded-plover-j-ornithol-home-range
Archive: Zenodo DOI `10.5281/zenodo.XXXXXXX` (to be added)

The analysis starts from cleaned GPS fixes (`data/`, restricted access, see below) and reproduces every number in the
paper's tables and figures: range-residency gate, AKDE home ranges, population mean,
excursion decomposition, between-year fidelity and neighbour overlap. The raw tag downloads
are not needed; `data_prep/make_analysis_data.R` documents how the cleaned files were made.

## Layout

```
data/            data dictionary, fitted models; the four data CSVs are restricted (see Data access)
data_prep/       provenance: raw files -> data/ (not needed to reproduce results)
R/               config.R (parameters), functions.R, map_functions.R
01_triage_and_residency.R   seasons, candidate bird-seasons, ctmm model selection (slow)
02_akde_and_population.R    AKDE areas, population mean (ctmm::meta), exploratory sex + mass model
03_excursions.R             dip-test screen, excursion decomposition (with vs without excursions)
04_fidelity.R               between-year overlap and nest distance (03CE, 03CF)
05_neighbour_overlap.R      pairwise overlap of neighbours (Jaccard + Bhattacharyya)
06_figures.R                maps and annual-cycle figure (needs internet for the basemap)
run_all.R                   runs steps 1-5
results/         tables written by the scripts (CSV/TXT)
figures/         figures written by the scripts
cache/           fitted ctmm objects (large; created on first run, not tracked)
```

## Data access

The tracking data (GPS fixes, tag metadata, biometrics, nest records) are not public because
we plan further analyses with them. They are freely available on request for any purpose:
request access to the restricted Zenodo record (DOI 10.5281/zenodo.24719182, https://doi.org/10.5281/zenodo.24719182) or write to the corresponding
author. Put the four files `tbpl_*.csv` in `data/` and the scripts run unchanged. Everything
else needed to reproduce the paper (code, fitted models, all result tables and figures, and
the data dictionary in `data/README.md`) is in this repository.

## How to run

Install R (>= 4.4) and the packages `ctmm`, `tidyverse`, `lubridate`, `sf`, `diptest`,
`geosphere`; for the figures also `maptiles`, `tidyterra`, `ggspatial`, `patchwork`,
`rnaturalearth`, `rnaturalearthdata`, `viridisLite`. The versions used are listed in
`results/sessionInfo.txt`. Then, from the repository root:

```r
Sys.setenv(TBPL_CORES = 2)        # cores for ctmm.select(); keep low on laptops
source("run_all.R")               # steps 1-5
source("06_figures.R")            # optional figures
```

or `LANG=en_US.UTF-8 Rscript run_all.R` from a terminal (a UTF-8 locale is needed because ctmm
model names contain the symbol for omega). Each step caches its fitted objects in `cache/`, so
an interrupted run resumes where it stopped; delete a file in `cache/` to force that fit again.
Use 1 to 2 cores on a machine with 8 GB RAM.

### Published models (default) and full model search

Several ctmm fits in this study sit close to a parameter boundary (for example the
range-residency verdicts for 03CB 2023-24, 04BB 2023-24 and 03CE 2024-25, and the
excursion-free and shared-projection refits). For such fits the optimiser can reach a
different optimum when the map projection, starting values or ctmm version change slightly.
To make the paper's numbers reproducible, the repository ships the fitted movement models
used in the paper:

```
data/published_residency_fits.rds           range-residency models (step 1) and the map projection each was fitted in
data/published_excursion_fits.rds           refits without excursion fixes (step 3)
data/published_shared_projection_fits.rds   shared-projection refits for fidelity and neighbour overlap (steps 4, 5)
```

By default (`TBPL_RESIDENCY=published`) the scripts reuse these models and recompute
everything else (areas, population mean, excursion screen, overlap, polygons) from the GPS
data, which takes about 1.5 hours. With `TBPL_RESIDENCY=search` the scripts instead refit
every model from scratch (`ctmm.select`, roughly 5 hours on an 8 GB laptop, the 03CE 2023-24
track alone takes about 5 hours). In tests, a fresh search chose a different model for some bird-seasons (for example 03CB
2023-24 and 049A 2023-24), so the range-residency verdicts for borderline birds are not
guaranteed to repeat. Use the default mode to reproduce the paper.

## Which script makes which result

| Paper element | Script | Output |
|---|---|---|
| Candidate bird-seasons, season definition, 28 Feb sensitivity | 01 | `results/triage_table.csv`, `feb28_sensitivity_check.csv` |
| Range-residency gate (Table S1) | 01 | `results/model_selection.csv` |
| 50% and 95% areas with CIs, DOF[area] (main table) | 02 | `results/homerange_areas.csv` |
| Population mean 95% range and forest plot (Fig. 3) | 02 | `results/meta_summary.txt`, `figures/meta_forest.png` |
| Exploratory sex + mass model (descriptive only, n = 8) | 02 | `results/covariate_model_summary.txt` |
| Dip-test screen of the excursion threshold | 03 | `results/threshold_specificity.csv` |
| Excursion counts, bouts, areas with and without excursions | 03 | `results/excursions.csv`, `excursion_bouts.csv`, `excursion_area_decomposition.csv` |
| Between-year overlap and nest distance | 04 | `results/fidelity.csv` |
| Neighbour overlap (core vs range) | 05 | `results/neighbour_overlap.csv`, `r4_all_pairs_screened.csv` |
| Fig. 1 map, 03CE annual track (Fig. 2) | 06 | `figures/spaceuse_overlay.png`, `03CE_annualcycle.png` |

## Key analysis choices

* Breeding season is 1 November to 15 February; a season is named by the two calendar years
  it spans. The unit of analysis is the bird-season.
* Candidate bird-seasons need at least 30 days and 100 fixes. A bird-season is range resident
  if an OU-family model is selected and the position timescale is resolved.
* Location error is estimated jointly with the movement parameters (`error = TRUE`, from
  HDOP and VDOP, which ctmm reads from the data; fixes without a 3D fix, VDOP = 100, form
  their own error class). No stationary-tag calibration data exist.
* Population inference uses one season per bird (the one with the higher DOF[area]).
* An excursion fix lies more than 4 km from the bird-season's own 50% core centroid
  (sensitivity at 3 and 5 km). Only three bird-seasons show a genuine excursion mode.

## Notes on reproducibility

`ctmm` fits are numerical optimisations. With the shipped published models, the tables in
`results/` reproduce the paper to within rounding. A fresh model search can differ (see above),
and ctmm version changes can shift fits further. `results/sessionInfo.txt`
records the software used to make the files in `results/`. Figures use online satellite
tiles, so their appearance can change over time.

## Licence

Code: MIT (`LICENSE`). Data (restricted Zenodo record): CC BY 4.0 (`LICENSE-data.md`).
