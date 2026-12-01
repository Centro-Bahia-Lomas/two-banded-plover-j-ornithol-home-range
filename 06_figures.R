# Step 6. Figures.
#   figures/meta_forest.png        population forest plot (written by step 2)
#   figures/spaceuse_overlay.png   Fig. 1: 50% / 95% AKDE contours of all resident bird-seasons + locator inset
#   figures/spaceuse_facets.png    one panel per resident bird-season
#   figures/03CE_annualcycle.png   03CE's two breeding ranges and the intervening non-breeding fixes
#   results/ud_polygons.gpkg       50% / 95% contours as a GeoPackage (UTM 19S)
# Needs an internet connection for the satellite basemap (falls back to a coastline).

source("R/config.R"); source("R/functions.R"); source("R/map_functions.R")
suppressPackageStartupMessages({ library(patchwork); library(ggplot2) })

uds <- readRDS(file.path(CACHE_DIR, "akde_uds.rds"))
seas <- read_fixes() %>% assign_fix_seasons()

ud_sf <- build_ud_sf(uds)
bb <- ud_bbox_buffered(ud_sf)
bm <- get_basemap(bb, zoom = 12)

# ---- Fig. 1 -----------------------------------------------------------------------
overlay <- build_overlay_map(ud_sf, bm, bb) +
  theme(plot.background = element_rect(fill = "white", color = NA))
inset <- build_locator_inset(bb)
# do not theme this composite with `&`: it would re-fill the inset's transparent background
overlay_final <- overlay + inset_element(inset, left = 0.68, bottom = 0.55, right = 0.98, top = 0.98)
ggsave(file.path(FIG_DIR, "spaceuse_overlay.png"), overlay_final,
       width = 200, height = 170, units = "mm", dpi = 300, bg = "white")
ggsave(file.path(FIG_DIR, "spaceuse_facets.png"), build_facet_map(ud_sf, bm, bb),
       width = 220, height = 220, units = "mm", dpi = 300)

gpkg <- file.path(RESULTS_DIR, "ud_polygons.gpkg")
if (file.exists(gpkg)) file.remove(gpkg)
sf::st_write(ud_sf, gpkg, layer = "ud_50_95", quiet = TRUE)

# ---- 03CE annual cycle ----------------------------------------------------------------
ud_one <- function(bs, label) {
  s <- ctmm::as.sf(uds[[bs]], level.UD = c(0.5, 0.95))
  s <- s[grepl(" est$", s$name), ]
  s$level <- as.numeric(sub(".* (\\d+)% est$", "\\1", s$name)) / 100
  s$season <- label
  sf::st_transform(s, UTM19S)[, c("season", "level")]
}
ud_both <- dplyr::bind_rows(ud_one("03CE 2023-24", "2023-24"), ud_one("03CE 2024-25", "2024-25"))

nb <- seas %>%
  dplyr::filter(individual.local.identifier == "03CE", is.na(season),
                timestamp >= as.POSIXct("2024-02-16", tz = "UTC"),
                timestamp <  as.POSIXct("2024-11-01", tz = "UTC")) %>%
  dplyr::arrange(timestamp)
log_step("intervening non-breeding fixes: ", nrow(nb))
nb_sf <- sf::st_as_sf(nb, coords = c("location.long", "location.lat"), crs = 4326) %>% sf::st_transform(UTM19S)
nb_line <- sf::st_sf(geometry = sf::st_sfc(sf::st_linestring(sf::st_coordinates(nb_sf)), crs = UTM19S))

bb2 <- ud_bbox_buffered(ud_both, expand = 0.2)
bbn <- sf::st_bbox(nb_sf)
bb2["xmin"] <- min(bb2["xmin"], bbn["xmin"]); bb2["xmax"] <- max(bb2["xmax"], bbn["xmax"])
bb2["ymin"] <- min(bb2["ymin"], bbn["ymin"]); bb2["ymax"] <- max(bb2["ymax"], bbn["ymax"])
bm2 <- get_basemap(bb2, zoom = 11)
cols <- c("2023-24" = "#0072B2", "2024-25" = "#D55E00")
p <- ggplot() +
  basemap_layers(bm2) +
  geom_sf(data = nb_line, color = "white", linewidth = 0.4, alpha = 0.8) +
  geom_sf(data = nb_sf, color = "yellow", size = 0.8, alpha = 0.6) +
  geom_sf(data = dplyr::filter(ud_both, level == 0.95), aes(fill = season, color = season), alpha = 0.25, linewidth = 0.4) +
  geom_sf(data = dplyr::filter(ud_both, level == 0.50), aes(color = season), fill = NA, linewidth = 0.9) +
  scale_fill_manual(values = cols, name = "Breeding season") +
  scale_color_manual(values = cols, name = "Breeding season") +
  coord_sf(xlim = bb2[c("xmin", "xmax")], ylim = bb2[c("ymin", "ymax")], expand = FALSE, crs = UTM19S) +
  ggspatial::annotation_scale(location = "bl", width_hint = 0.25) +
  ggspatial::annotation_north_arrow(location = "tr", style = ggspatial::north_arrow_minimal()) +
  labs(title = "Bird 03CE: breeding-season fidelity across an annual cycle",
       subtitle = "95%/50% AKDE UDs (2023-24 vs 2024-25) with intervening\nnon-breeding fixes (yellow, Feb-Oct 2024)") +
  theme_minimal() +
  theme(axis.title = element_blank(), plot.background = element_rect(fill = "white", color = NA))
ggsave(file.path(FIG_DIR, "03CE_annualcycle.png"), p, width = 200, height = 170, units = "mm", dpi = 300, bg = "white")
log_step("step 6 done")
