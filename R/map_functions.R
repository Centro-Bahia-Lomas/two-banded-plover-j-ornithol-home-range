# Map helper functions for the space-use figures (Fig. 1 and the annual-cycle figure).
# Basemap tiles are fetched online (Esri.WorldImagery via maptiles); if the fetch
# fails the functions fall back to a Natural Earth coastline.
# CRS discipline: geometry and area work in UTM 19S (EPSG:32719, UTM19S in config.R).

#' Build one combined sf of 50%/95% AKDE UD point-estimate contours
#' (all confirmed residents), reprojected to UTM 19S, with an area_ha column.
build_ud_sf <- function(uds, level.UD = c(0.50, 0.95)) {
  purrr::imap_dfr(uds, function(ud, id) {
    s <- ctmm::as.sf(ud, level.UD = level.UD)
    s <- s[grepl(" est$", s$name), ]
    s$level <- as.numeric(sub(".* (\\d+)% est$", "\\1", s$name)) / 100
    s$bird_id <- id
    s <- sf::st_transform(s, UTM19S)
    s$area_ha <- as.numeric(sf::st_area(s)) / 1e4
    s[, c("bird_id", "level", "area_ha")]
  })
}

#' Union-buffer bbox (in UTM19S) around all UD polygons, expanded ~15% per side
ud_bbox_buffered <- function(ud_sf, expand = 0.15) {
  bb <- sf::st_bbox(ud_sf)
  w <- unname(bb["xmax"] - bb["xmin"]); h <- unname(bb["ymax"] - bb["ymin"])
  sf::st_bbox(c(
    xmin = unname(bb["xmin"]) - w * expand, xmax = unname(bb["xmax"]) + w * expand,
    ymin = unname(bb["ymin"]) - h * expand, ymax = unname(bb["ymax"]) + h * expand
  ), crs = sf::st_crs(UTM19S))
}

#' Try maptiles Esri.WorldImagery; fall back to rnaturalearth coastline
#' Returns list(type = "tiles"|"coastline", obj = ..., attribution = ...)
get_basemap <- function(bbox_utm, zoom = 12) {
  bbox_sf <- sf::st_as_sfc(bbox_utm)
  tiles <- tryCatch(
    maptiles::get_tiles(bbox_sf, provider = "Esri.WorldImagery", zoom = zoom, crop = TRUE),
    error = function(e) NULL
  )
  if (!is.null(tiles)) {
    message("Basemap: Esri.WorldImagery tiles (online)")
    return(list(type = "tiles", obj = tiles,
                attribution = "Imagery © Esri, Maxar, Earthstar Geographics"))
  }
  message("Basemap: tile fetch failed -> falling back to rnaturalearth coastline (offline)")
  land <- rnaturalearth::ne_countries(scale = "large", returnclass = "sf")
  land <- sf::st_transform(land, UTM19S)
  land_crop <- suppressWarnings(sf::st_crop(land, bbox_utm))
  list(type = "coastline", obj = land_crop, attribution = "Natural Earth")
}

#' Breeding-season fixes for residents only, as an sf point layer in UTM19S
build_fix_sf <- function(clipped, resident_ids) {
  clipped %>%
    dplyr::filter(individual.local.identifier %in% resident_ids) %>%
    sf::st_as_sf(coords = c("location.long", "location.lat"), crs = 4326) %>%
    sf::st_transform(UTM19S) %>%
    dplyr::rename(bird_id = individual.local.identifier)
}

# Okabe-Ito (8 colors) extended with 2 more colorblind-safe hues (viridis
# endpoints) now that bird-season units can exceed 8 categories (e.g. 10
# resident bird-seasons after the season split).
OKABE_ITO <- c("#E69F00","#56B4E9","#009E73","#F0E442","#0072B2","#D55E00","#CC79A7","#999999",
               "#000000", viridisLite::viridis(1, begin = 0.5))

#' Base ggplot layers: basemap + attribution, shared by overlay & facet plots
basemap_layers <- function(bm) {
  if (bm$type == "tiles") {
    list(
      tidyterra::geom_spatraster_rgb(data = bm$obj, maxcell = 5e6),
      ggplot2::labs(caption = bm$attribution)
    )
  } else {
    list(
      ggplot2::geom_sf(data = bm$obj, fill = "grey85", color = "grey50", inherit.aes = FALSE),
      ggplot2::labs(caption = bm$attribution)
    )
  }
}

#' Main overlay figure: all residents' 50%/95% UDs on one panel
build_overlay_map <- function(ud_sf, bm, bb, fix_sf = NULL, show_points = FALSE) {
  ud95 <- dplyr::filter(ud_sf, level == 0.95)
  ud50 <- dplyr::filter(ud_sf, level == 0.50)
  ids <- sort(unique(ud_sf$bird_id))
  pal <- stats::setNames(OKABE_ITO[seq_along(ids)], ids)

  p <- ggplot2::ggplot() +
    basemap_layers(bm)

  if (show_points && !is.null(fix_sf)) {
    p <- p + ggplot2::geom_sf(data = fix_sf, ggplot2::aes(color = bird_id), size = 0.4, alpha = 0.1, show.legend = FALSE)
  }

  p <- p +
    ggplot2::geom_sf(data = ud95, ggplot2::aes(fill = bird_id, color = bird_id), alpha = 0.25, linewidth = 0.4) +
    ggplot2::geom_sf(data = ud50, ggplot2::aes(color = bird_id), fill = NA, linewidth = 0.9) +
    ggplot2::scale_fill_manual(values = pal, name = "Bird") +
    ggplot2::scale_color_manual(values = pal, name = "Bird") +
    ggplot2::coord_sf(xlim = bb[c("xmin","xmax")], ylim = bb[c("ymin","ymax")], expand = FALSE, crs = UTM19S) +
    ggspatial::annotation_scale(location = "bl", width_hint = 0.25) +
    ggspatial::annotation_north_arrow(location = "tr", style = ggspatial::north_arrow_minimal()) +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.title = ggplot2::element_blank(),
                   plot.background = ggplot2::element_rect(fill = "white", color = NA))
  p
}

#' Facet figure: one panel per resident, shared basemap extent
build_facet_map <- function(ud_sf, bm, bb, fix_sf = NULL, show_points = FALSE) {
  ud95 <- dplyr::filter(ud_sf, level == 0.95)
  ud50 <- dplyr::filter(ud_sf, level == 0.50)
  ids <- sort(unique(ud_sf$bird_id))
  pal <- stats::setNames(OKABE_ITO[seq_along(ids)], ids)

  p <- ggplot2::ggplot() +
    basemap_layers(bm)

  if (show_points && !is.null(fix_sf)) {
    p <- p + ggplot2::geom_sf(data = fix_sf, size = 0.3, alpha = 0.1, color = "white")
  }

  p <- p +
    ggplot2::geom_sf(data = ud95, ggplot2::aes(fill = bird_id, color = bird_id), alpha = 0.25, linewidth = 0.3, show.legend = FALSE) +
    ggplot2::geom_sf(data = ud50, ggplot2::aes(color = bird_id), fill = NA, linewidth = 0.7, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = pal) +
    ggplot2::scale_color_manual(values = pal) +
    ggplot2::coord_sf(xlim = bb[c("xmin","xmax")], ylim = bb[c("ymin","ymax")], expand = FALSE, crs = UTM19S) +
    ggplot2::facet_wrap(~bird_id) +
    ggspatial::annotation_scale(location = "bl", width_hint = 0.3, text_cex = 0.6) +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.title = ggplot2::element_blank(), axis.text = ggplot2::element_text(size = 6))
  p
}

#' Small southern-South-America locator inset with a red bbox rectangle
build_locator_inset <- function(bb_utm) {
  bb_wgs <- sf::st_bbox(sf::st_transform(sf::st_as_sfc(bb_utm), 4326))
  land <- rnaturalearth::ne_countries(scale = "medium", continent = "South America", returnclass = "sf")
  rect <- sf::st_as_sfc(bb_wgs)

  ggplot2::ggplot() +
    ggplot2::geom_sf(data = land, fill = "grey85", color = "grey40", linewidth = 0.2) +
    ggplot2::geom_sf(data = rect, fill = NA, color = "red", linewidth = 0.8) +
    # study-area marker: the bbox itself is too small to see at inset scale, so add a
    # filled red dot with a white halo plus an open ring (reviewer request, J Ornithol)
    ggplot2::geom_sf(data = sf::st_centroid(rect), shape = 21, fill = "red", color = "white",
                     size = 3.2, stroke = 0.9) +
    ggplot2::geom_sf(data = sf::st_centroid(rect), shape = 1, color = "red", size = 8, stroke = 1) +
    ggplot2::coord_sf(ylim = c(-56, -20), xlim = c(-76, -53), expand = FALSE) +
    ggplot2::theme_void() +
    ggplot2::theme(
      panel.background = ggplot2::element_blank(),
      plot.background = ggplot2::element_blank(),
      legend.background = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(0, 0, 0, 0)
    )
}
