###############################################################################
# rnr_maps.R (compact version)
# Sampling-site maps for "1. RnR dms analysis workflow.R".
#
# Used from the MAPS section of the main workflow, which stays as it is:
#   source_url_once(url = ".../rnr_maps.R?raw=TRUE", script_name = "rnr_maps", ...)
#   make_rnr_base_map()                # base_map + divxlims for the later scatterpie maps
#   run_rnr_maps(maps = maps_to_make)  # draws the maps
#
# Maps drawn (into <output_dir>/plots/Maps):
#   2 "site_ordered"     Map_02_Sites_ordered_labels    (default)
#   4 "species_ordered"  Map_04_Species_ordered_labels  (default)
#   maps = "default", "all", c(2, 4), "none"
#
# Needs: filtered_site_summary (with long, lat and optionally n_filtered),
# output_dir, site_col_name, species_col_name, site_colours, sp_colours.
# Optional: sp_shapes, fullspecies.
# Any setting below can be overridden by assigning it before run_rnr_maps().
###############################################################################

rnr_maps_env <- environment()

#### 1. Settings ##############################################################
local({
  map_save_pdf            <- FALSE # TRUE also saves PDFs
  map_dpi                 <- 600
  map_min_span_deg        <- 0.02  # smallest map extent (deg; 0.02 is ~2 km)
  map_min_padding_deg     <- 0.004 # smallest padding around the sites (deg)
  map_detail_pad_fraction <- 0.04  # padding as a share of the site spread; smaller = more zoomed in
  map_label_column_gap    <- 0.02  # gap between the sites and the label column (share of map width)
  map_ordered_max_aspect  <- 2.4   # widest panel shape (width/height) for Maps 02 and 04
  map_min_detail_aspect   <- 0.72
  for (nm in setdiff(ls(), "nm")) if (!exists(nm, envir = rnr_maps_env, inherits = FALSE)) assign(nm, get(nm), envir = rnr_maps_env)
})

#### 2. Helpers ###############################################################
map_setting_value <- function(name, default) {
  value <- suppressWarnings(as.numeric(get0(name, ifnotfound = default)))[1]
  if (!is.finite(value) || value < 0) default else value
}

parse_map_coordinate <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "NaN", "NULL")] <- NA_character_
  neg <- grepl("[SsWw]", x); pos <- grepl("[NnEe]", x)
  comma <- grepl("^[[:space:]]*[+-]?[0-9]+,[0-9]+[[:space:]]*[NSEWnsew]?[[:space:]]*$", x) & !grepl("\\.", x)
  x[comma] <- sub(",", ".", x[comma], fixed = TRUE)
  value <- suppressWarnings(as.numeric(gsub("[NSEWnsew°º[:space:]]", "", x)))
  value[neg] <- -abs(value[neg]); value[pos] <- abs(value[pos])
  value
}

clean_map_label <- function(x) trimws(gsub("[[:space:]]+", " ", gsub("_+", " ", as.character(x))))
format_sample_count <- function(x) formatC(as.integer(round(x)), format = "d", big.mark = ",")

complete_map_palette <- function(groups, supplied = NULL, chroma = 70, luminance = 55) {
  groups <- unique(as.character(groups)); n <- length(groups)
  defaults <- grDevices::hcl(h = seq(15, 375, length.out = n + 1L)[seq_len(n)], c = chroma, l = luminance)
  out <- stats::setNames(defaults, groups)
  if (length(supplied)) {
    supplied <- stats::setNames(as.character(supplied), names(supplied))
    if (is.null(names(supplied))) out[seq_len(min(length(supplied), n))] <- supplied[seq_len(min(length(supplied), n))]
    else { shared <- intersect(groups, names(supplied)); out[shared] <- supplied[shared] }
  }
  bad <- is.na(out) | !nzchar(out) | !vapply(out, function(z) !inherits(try(grDevices::col2rgb(z), silent = TRUE), "try-error"), logical(1))
  out[bad] <- defaults[bad]
  scales::alpha(out, 1)
}

complete_map_shapes <- function(groups, supplied = NULL) {
  groups <- unique(as.character(groups))
  defaults <- rep(c(21:25, 16, 17, 15, 18, 8, 3, 4, 7, 9, 10, 12), length.out = length(groups))
  out <- stats::setNames(defaults, groups)
  if (length(supplied)) {
    nms <- names(supplied); supplied <- suppressWarnings(as.numeric(supplied))
    if (is.null(nms)) out[seq_len(min(length(supplied), length(groups)))] <- supplied[seq_len(min(length(supplied), length(groups)))]
    else { shared <- intersect(groups, nms); out[shared] <- supplied[match(shared, nms)] }
  }
  out[!is.finite(out)] <- defaults[!is.finite(out)]
  out
}

# Map extent around the sites, never smaller than map_min_span_deg
make_map_limits <- function(df, pad_fraction = map_setting_value("map_detail_pad_fraction", 0.04),
                            minimum_span = map_setting_value("map_min_span_deg", 0.02),
                            minimum_padding = map_setting_value("map_min_padding_deg", 0.004)) {
  x <- range(df$long, na.rm = TRUE); y <- range(df$lat, na.rm = TRUE)
  x_span <- max(diff(x), minimum_span); y_span <- max(diff(y), minimum_span)
  x_pad <- max(minimum_padding, x_span * pad_fraction); y_pad <- max(minimum_padding, y_span * pad_fraction)
  list(xlim = pmax(94.5, pmin(170.5, mean(x) + c(-0.5, 0.5) * x_span + c(-x_pad, x_pad))),
       ylim = pmax(-56.5, pmin(-7.5, mean(y) + c(-0.5, 0.5) * y_span + c(-y_pad, y_pad))))
}

# Widens a very tall extent so the map is not a thin strip
ensure_minimum_map_aspect <- function(limits, minimum_aspect = 0.72) {
  k <- max(0.25, cos(mean(limits$ylim) * pi / 180))
  if (diff(limits$xlim) * k / diff(limits$ylim) < minimum_aspect)
    limits$xlim <- mean(limits$xlim) + c(-0.5, 0.5) * diff(limits$ylim) * minimum_aspect / k
  limits
}

# Pads x or y so the panel shape stays between minimum and maximum aspect
constrain_map_geographic_limits <- function(limits, minimum_aspect = 2 / 3, maximum_aspect = 3 / 2) {
  xlim <- limits$xlim; ylim <- limits$ylim
  k <- max(0.20, cos(mean(ylim) * pi / 180)); aspect <- diff(xlim) * k / diff(ylim)
  if (aspect < minimum_aspect) xlim <- xlim + c(-0.5, 0.5) * (minimum_aspect * diff(ylim) / k - diff(xlim))
  if (aspect > maximum_aspect) ylim <- ylim + c(-0.5, 0.5) * (diff(xlim) * k / maximum_aspect - diff(ylim))
  list(xlim = xlim, ylim = ylim)
}

# Axis labels with as many decimals as the tick spacing needs
format_degrees <- function(x, pos, neg) {
  steps <- diff(sort(unique(x[is.finite(x)]))); steps <- steps[steps > 0]
  digits <- if (length(steps)) max(0, min(4, ceiling(-log10(min(steps)) - 1e-9))) else 2
  out <- paste0(formatC(abs(x), format = "f", digits = digits), "°", ifelse(x < 0, neg, pos))
  out[is.na(x)] <- NA
  out
}
format_longitude <- function(x) format_degrees(x, "E", "W")
format_latitude <- function(x) format_degrees(x, "N", "S")

make_map_base <- function(limits, title, subtitle = NULL, caption = NULL, maximum_aspect = 3 / 2) {
  limits <- constrain_map_geographic_limits(limits, maximum_aspect = maximum_aspect)
  p <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = aus_states, fill = "#F4F0E6", colour = "#6F7C82", linewidth = 0.35) +
    ggplot2::scale_x_continuous(breaks = scales::breaks_pretty(n = 5), labels = format_longitude, expand = ggplot2::expansion(mult = 0)) +
    ggplot2::scale_y_continuous(breaks = scales::breaks_pretty(n = 5), labels = format_latitude, expand = ggplot2::expansion(mult = 0)) +
    ggplot2::coord_sf(crs = sf::st_crs(4326), xlim = limits$xlim, ylim = limits$ylim, expand = FALSE, clip = "on") +
    ggplot2::labs(title = title, subtitle = subtitle, x = "Longitude", y = "Latitude", caption = caption) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      panel.background = ggplot2::element_rect(fill = "#EAF3F5", colour = NA),
      panel.grid.major = ggplot2::element_line(colour = scales::alpha("white", 0.9), linewidth = 0.4),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, colour = "#A7B1B5", linewidth = 0.45),
      axis.text = ggplot2::element_text(colour = "#48565C", size = 8),
      axis.title = ggplot2::element_text(colour = "#334148", size = 9, face = "bold"),
      plot.title = ggplot2::element_text(colour = "#17252B", size = 15, face = "bold"),
      plot.subtitle = ggplot2::element_text(colour = "#48565C", size = 9, margin = ggplot2::margin(b = 6)),
      plot.caption = ggplot2::element_text(colour = "#65737A", size = 7, hjust = 0),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      legend.title = ggplot2::element_text(face = "bold", size = 8), legend.text = ggplot2::element_text(size = 7),
      plot.margin = ggplot2::margin(8, 10, 8, 8))
  if (max(diff(limits$xlim) * max(0.25, cos(mean(limits$ylim) * pi / 180)), diff(limits$ylim)) <= 7)
    p <- p + ggspatial::annotation_scale(location = "bl", width_hint = 0.18, style = "ticks", line_col = "#334148",
                                         text_col = "#334148", text_cex = 0.62, pad_x = grid::unit(0.35, "cm"), pad_y = grid::unit(0.35, "cm"))
  p + ggspatial::annotation_north_arrow(location = "tl", which_north = "true", height = grid::unit(0.75, "cm"), width = grid::unit(0.75, "cm"),
                                        pad_x = grid::unit(0.35, "cm"), pad_y = grid::unit(0.35, "cm"),
                                        style = ggspatial::north_arrow_minimal(line_col = "#334148", fill = "#334148", text_col = "#334148", text_size = 7))
}

# Keeps a figure between minimum_aspect and maximum_aspect (width/height);
# also used by the fastDiversity maps in the main workflow.
constrain_map_output_dimensions <- function(dimensions, minimum_aspect = 2 / 3, maximum_aspect = NULL) {
  if (is.null(maximum_aspect)) maximum_aspect <- 3 / 2
  w <- as.numeric(dimensions["width"]); h <- as.numeric(dimensions["height"])
  if (!is.finite(w) || !is.finite(h) || w <= 0 || h <= 0) return(dimensions)
  if (w / h < minimum_aspect) w <- h * minimum_aspect
  if (w / h > maximum_aspect) h <- w / maximum_aspect
  c(width = w, height = h)
}

# Figure size (cm) for an ordered-label map: tall enough for one row per label
ordered_map_dimensions <- function(limits, n_labels) {
  aspect <- diff(limits$xlim) * max(0.25, cos(mean(limits$ylim) * pi / 180)) / diff(limits$ylim)
  height <- max(min(44, max(18, 24 / sqrt(min(4.5, max(0.18, aspect))))), min(80, 11 + 0.46 * n_labels))
  c(width = min(52, max(28, (height - 7) * aspect + 5)), height = height)
}

# North-to-south label column to the right of the sites. Its width comes from
# the printed width of the longest label, so it fits at any zoom.
make_ordered_label_column <- function(site_df, limits, text_size) {
  out <- dplyr::arrange(site_df, dplyr::desc(.data$lat), .data$long)
  n <- nrow(out); x_span <- diff(limits$xlim)
  out$label_long <- limits$xlim[2] + map_setting_value("map_label_column_gap", 0.02) * x_span
  out$label_text_long <- out$label_long + 0.015 * x_span
  chars <- max(nchar(out$display_site), na.rm = TRUE)
  label_cm <- chars * text_size * 0.056 + 0.4
  max_aspect <- map_setting_value("map_ordered_max_aspect", 2.4)
  expand <- function(space) {
    l <- limits; l$xlim[2] <- max(l$xlim[2], out$label_text_long[1] + space * 1.02)
    constrain_map_geographic_limits(l, maximum_aspect = max_aspect)
  }
  fits <- function(space) {
    l <- expand(space)
    d <- constrain_map_output_dimensions(ordered_map_dimensions(l, n), maximum_aspect = max_aspect)
    aspect <- diff(l$xlim) * cos(mean(l$ylim) * pi / 180) / diff(l$ylim)
    space / diff(l$xlim) * min(d[["width"]] - 4, (d[["height"]] - 9) * aspect) >= label_cm
  }
  space <- min(6, x_span * (0.035 + 0.0065 * chars * text_size / 3))
  for (i in 1:60) { if (fits(space)) break; space <- space * 1.12 }
  limits <- expand(space)
  y <- limits$ylim + c(0.025, -0.025) * diff(limits$ylim)
  even <- if (n == 1) mean(y) else seq(y[2], y[1], length.out = n)
  geo <- if (n == 1 || diff(range(out$lat)) == 0) even else scales::rescale(out$lat, to = y, from = range(out$lat))
  out$label_lat <- 0.78 * even + 0.22 * geo
  list(data = out, limits = limits)
}

save_map_plot <- function(stem, plot, dimensions) {
  dimensions <- constrain_map_output_dimensions(dimensions, maximum_aspect = map_ordered_max_aspect)
  files <- file.path(maps_dir, paste0(stem, c(".png", if (isTRUE(map_save_pdf)) ".pdf")))
  for (f in files) ggplot2::ggsave(f, plot, width = dimensions[["width"]], height = dimensions[["height"]], units = "cm",
                                   dpi = map_dpi, bg = "white", limitsize = FALSE)
  saved_map_files <<- c(saved_map_files, files)
}

# Single right-hand label column for the base map extent (used by make_rnr_base_map)
label_column_xlim <- function(df, xlim, ylim) {
  chars <- max(nchar(as.character(df$site_label)), na.rm = TRUE)
  margin <- if (chars <= 4) 0.07 else if (chars <= 10) 0.12 else if (chars <= 20) 0.20 else if (chars <= 35) 0.30 else 0.44
  c(xlim[1], max(xlim[2], max(df$long, na.rm = TRUE) + diff(xlim) * (0.1 + margin)))
}

#### 3. Inset scoring (used by the fastDiversity maps in the main workflow) ###
# Scores candidate inset positions: penalises covered sites, connector lines
# crossing sites, land under the inset, overlaps and distance to the cluster.
score_map_inset_candidates <- function(candidates, coordinates, map_limits, focus_xlim = NULL, focus_ylim = NULL,
                                       point_buffer = 0.018, land_sf = NULL, reserved_positions = list()) {
  setting <- function(name, default) { v <- suppressWarnings(as.numeric(get0(name, envir = .GlobalEnv, ifnotfound = default)))[1]; if (is.finite(v)) v else default }
  xs <- diff(map_limits$xlim); ys <- diff(map_limits$ylim); nc <- nrow(candidates)
  candidates$xmin_data <- map_limits$xlim[1] + candidates$left * xs
  candidates$xmax_data <- map_limits$xlim[1] + candidates$right * xs
  candidates$ymin_data <- map_limits$ylim[1] + candidates$bottom * ys
  candidates$ymax_data <- map_limits$ylim[1] + candidates$top * ys
  px <- (coordinates$long - map_limits$xlim[1]) / xs; py <- (coordinates$lat - map_limits$ylim[1]) / ys
  inside <- function(l, r, b, t) px >= l - point_buffer & px <= r + point_buffer & py >= b - point_buffer & py <= t + point_buffer
  candidates$covered_sites <- vapply(seq_len(nc), function(i) sum(inside(candidates$left[i], candidates$right[i], candidates$bottom[i], candidates$top[i]), na.rm = TRUE), integer(1))

  # Share of each candidate rectangle on land, from a grid of points
  if (is.null(land_sf)) land_sf <- get0("aus_states", envir = .GlobalEnv, ifnotfound = NULL)
  candidates$land_fraction <- tryCatch({
    g <- max(6L, as.integer(setting("map_inset_land_grid_size", 14)))
    grid <- dplyr::bind_rows(lapply(seq_len(nc), function(i) {
      dx <- (candidates$xmax_data[i] - candidates$xmin_data[i]) / g; dy <- (candidates$ymax_data[i] - candidates$ymin_data[i]) / g
      expand.grid(id = i, long = seq(candidates$xmin_data[i] + dx / 2, by = dx, length.out = g),
                  lat = seq(candidates$ymin_data[i] + dy / 2, by = dy, length.out = g))
    }))
    pts <- sf::st_as_sf(grid, coords = c("long", "lat"), crs = 4326)
    on_land <- lengths(suppressWarnings(sf::st_intersects(pts, sf::st_transform(land_sf, 4326)))) > 0
    as.numeric(tapply(on_land, grid$id, mean)[as.character(seq_len(nc))])
  }, error = function(e) rep(0.5, nc))
  candidates$water_fraction <- 1 - candidates$land_fraction

  # Overlap with insets already placed
  overlaps <- function(gap) vapply(seq_len(nc), function(i) sum(vapply(reserved_positions, function(r) {
    if (is.null(r) || !all(c("left", "right", "bottom", "top") %in% names(r))) return(FALSE)
    min(candidates$right[i], r$right) - max(candidates$left[i], r$left) > -gap &&
      min(candidates$top[i], r$top) - max(candidates$bottom[i], r$bottom) > -gap
  }, logical(1))), integer(1))
  candidates$inset_overlaps <- if (length(reserved_positions)) overlaps(0.012) else 0L
  candidates$inset_spacing_violations <- if (length(reserved_positions)) overlaps(setting("map_inset_min_spacing", 0.065)) else 0L

  # Distance to the zoomed cluster, and sites crossed by the two connector lines
  candidates$distance_to_focus <- 0; candidates$connector_crossings <- 0L
  if (!is.null(focus_xlim) && !is.null(focus_ylim) && all(is.finite(c(focus_xlim, focus_ylim)))) {
    fl <- (focus_xlim[1] - map_limits$xlim[1]) / xs; fr <- (focus_xlim[2] - map_limits$xlim[1]) / xs
    fb <- (focus_ylim[1] - map_limits$ylim[1]) / ys; ft <- (focus_ylim[2] - map_limits$ylim[1]) / ys
    fx <- mean(c(fl, fr)); fy <- mean(c(fb, ft)); buffer <- setting("map_inset_connector_buffer", 0.022)
    seg_dist <- function(x0, y0, x1, y1) {
      sx <- x1 - x0; sy <- y1 - y0; len2 <- sx^2 + sy^2
      t <- if (len2 > 0) pmin(1, pmax(0, ((px - x0) * sx + (py - y0) * sy) / len2)) else 0
      sqrt((px - x0 - t * sx)^2 + (py - y0 - t * sy)^2)
    }
    for (i in seq_len(nc)) {
      cx <- mean(c(candidates$left[i], candidates$right[i])); cy <- mean(c(candidates$bottom[i], candidates$top[i]))
      candidates$distance_to_focus[i] <- sqrt((cx - fx)^2 + (cy - fy)^2)
      sx <- if (cx < fx) fl else fr; tx <- if (fx < cx) candidates$left[i] else candidates$right[i]
      eligible <- !inside(fl, fr, fb, ft) & !inside(candidates$left[i], candidates$right[i], candidates$bottom[i], candidates$top[i])
      candidates$connector_crossings[i] <- sum(eligible & pmin(seg_dist(sx, ft, tx, candidates$top[i]),
                                                               seg_dist(sx, fb, tx, candidates$bottom[i])) <= buffer, na.rm = TRUE)
    }
  }
  candidates$layout_score <- setting("map_inset_site_penalty", 100) * candidates$covered_sites +
    setting("map_inset_connector_penalty", 12) * candidates$connector_crossings +
    setting("map_inset_land_penalty", 10) * candidates$land_fraction +
    setting("map_inset_overlap_penalty", 1000) * (candidates$inset_overlaps + candidates$inset_spacing_violations) +
    setting("map_inset_distance_penalty", 0.35) * candidates$distance_to_focus
  candidates
}

#### 4. Main functions ########################################################
# base_map, divxlims and divylims for the scatterpie maps later in the workflow
make_rnr_base_map <- function(envir = rnr_maps_env) {
    df <- get("filtered_site_summary", envir = envir)
    df <- data.frame(long = suppressWarnings(as.numeric(df$long)), lat = suppressWarnings(as.numeric(df$lat)),
                     site_label = as.character(df[[site_col_name]]))
    df <- df[is.finite(df$long) & is.finite(df$lat), , drop = FALSE]
    if (!nrow(df)) stop("No valid coordinates found in filtered_site_summary for mapping.", call. = FALSE)
    sites <- stats::aggregate(cbind(long, lat) ~ site_label, df, mean)
    # same extent rule as before: 5.5% padding, ~1.35 aspect, room on the right for labels
    pad <- map_setting_value("map_min_padding_deg", 0.004)
    xr <- range(sites$long); yr <- range(sites$lat)
    xs <- if (diff(xr) > 0) diff(xr) else 2 * pad; ys <- if (diff(yr) > 0) diff(yr) else 2 * pad
    xlim <- xr + c(-1, 1) * max(xs * 0.055, pad); ylim <- yr + c(-1, 1) * max(ys * 0.055, pad)
    aspect <- diff(xlim) / diff(ylim)
    if (aspect < 1 / 1.35) xlim <- xlim + c(-1, 1) * (diff(ylim) / 1.35 - diff(xlim)) / 2
    if (aspect > 1.35) ylim <- ylim + c(-1, 1) * (diff(xlim) / 1.35 - diff(ylim)) / 2
    divxlims <- label_column_xlim(sites, xlim, ylim); divylims <- ylim
    base_map <- ggplot2::ggplot() +
      ggplot2::geom_sf(data = ozmaps::abs_ste, fill = "grey96", colour = "grey35", linewidth = 0.25) +
      ggplot2::coord_sf(xlim = divxlims, ylim = divylims, expand = FALSE) +
      ggplot2::labs(x = NULL, y = NULL) + ggplot2::theme_bw(base_size = 9) +
      ggplot2::theme(panel.grid.major = ggplot2::element_line(colour = "grey90", linewidth = 0.15),
                     panel.grid.minor = ggplot2::element_blank(),
                     axis.text.x = ggplot2::element_text(angle = 90, size = 6), axis.text.y = ggplot2::element_text(size = 6),
                     axis.title = ggplot2::element_blank(), legend.background = ggplot2::element_blank(),
                     legend.key = ggplot2::element_blank())
  assign("divxlims", divxlims, envir = envir); assign("divylims", divylims, envir = envir)
  assign("base_map", base_map, envir = envir)
  invisible(base_map)
}

# Draws the requested maps; returns the saved file paths (invisibly)
run_rnr_maps <- function(maps = "default", save_pdf = NULL, dpi = NULL, stop_on_error = FALSE, envir = rnr_maps_env) {
  maps <- tolower(as.character(unlist(maps)))
  if (!length(maps) || any(maps %in% c("none", "false"))) { message("MAPS: no maps requested; skipped."); return(invisible(character())) }
  wanted <- c(site = any(maps %in% c("default", "all", "site_ordered", "2", "02", "map_02")),
              species = any(maps %in% c("default", "all", "species_ordered", "4", "04", "map_04")))
  other <- setdiff(maps, c("default", "all", "site_ordered", "species_ordered", "2", "02", "map_02", "4", "04", "map_04"))
  if (length(other)) warning("MAPS: this compact rnr_maps.R draws only Maps 02 and 04; ignored: ", paste(other, collapse = ", "), call. = FALSE)
  if (!is.null(save_pdf)) assign("map_save_pdf", isTRUE(save_pdf), envir = envir)
  if (!is.null(dpi)) assign("map_dpi", dpi, envir = envir)

  keep <- function(name, value) assign(name, value, envir = envir)
  draw <- function() {
    for (p in c("ggplot2", "dplyr", "sf", "ozmaps", "ggspatial", "colorspace", "scales"))
      if (!requireNamespace(p, quietly = TRUE)) stop("Install the package ", p, " for the map section.", call. = FALSE)
    maps_dir <- file.path(output_dir, "plots", "Maps"); dir.create(maps_dir, recursive = TRUE, showWarnings = FALSE)
    keep("maps_dir", maps_dir); keep("saved_map_files", character())

    # Coordinates: parse, fix swapped lat/long and missing minus signs, drop points outside Australia
    d <- as.data.frame(filtered_site_summary, stringsAsFactors = FALSE)
    d$site_label <- as.character(d[[site_col_name]]); d$species_label <- as.character(d[[species_col_name]])
    d$site_label[is.na(d$site_label) | !nzchar(d$site_label)] <- "Unknown_site"
    d$species_label[is.na(d$species_label) | !nzchar(d$species_label)] <- "Unknown_species"
    d$long_raw <- d$long; d$lat_raw <- d$lat
    d$long <- parse_map_coordinate(d$long_raw); d$lat <- parse_map_coordinate(d$lat_raw)
    swap <- is.finite(d$long) & is.finite(d$lat) & abs(d$long) >= 8 & abs(d$long) <= 56 & abs(d$lat) >= 95 & abs(d$lat) <= 170
    d[swap, c("long", "lat")] <- d[swap, c("lat", "long")]
    lat_fix <- is.finite(d$lat) & d$lat >= 8 & d$lat <= 56; d$lat[lat_fix] <- -d$lat[lat_fix]
    long_fix <- is.finite(d$long) & d$long <= -95 & d$long >= -170; d$long[long_fix] <- -d$long[long_fix]
    d$valid_for_map <- is.finite(d$long) & is.finite(d$lat) & d$long >= 95 & d$long <= 170 & d$lat >= -56 & d$lat <= -8
    d$coordinate_qc <- ifelse(!d$valid_for_map, "excluded: missing or outside broad Australian bounds",
                       ifelse(swap, "included: latitude/longitude swapped",
                       ifelse(lat_fix, "included: latitude sign corrected",
                       ifelse(long_fix, "included: longitude sign corrected", "included"))))
    qc_file <- file.path(maps_dir, "Map_coordinate_QC.csv")
    utils::write.csv(d[, c(species_col_name, site_col_name, "long_raw", "lat_raw", "long", "lat", "coordinate_qc")], qc_file, row.names = FALSE, na = "")
    if (any(swap | lat_fix | long_fix)) message("Map coordinate QC corrected ", sum(swap | lat_fix | long_fix), " row(s); see ", qc_file)
    if (any(!d$valid_for_map)) warning("Map coordinate QC excluded ", sum(!d$valid_for_map), " row(s); see ", qc_file, call. = FALSE)
    d <- d[d$valid_for_map, , drop = FALSE]
    if (!nrow(d)) stop("No valid Australian coordinates remain; see ", qc_file, call. = FALSE)
    d$n_filtered <- if ("n_filtered" %in% names(d)) suppressWarnings(as.numeric(d$n_filtered)) else 1
    d$n_filtered[!is.finite(d$n_filtered) | d$n_filtered < 0] <- 1
    d$plot_n <- pmax(d$n_filtered, 1)
    keep("map_df", d)

    # One row per site, and per site x species population
    summarise_sites <- function(...) dplyr::summarise(dplyr::group_by(d, ...),
      long = stats::weighted.mean(long, plot_n), lat = stats::weighted.mean(lat, plot_n),
      n_filtered = sum(n_filtered), plot_n = sum(plot_n), .groups = "drop")
    sites <- summarise_sites(site_label)
    sites$display_site <- paste0(clean_map_label(sites$site_label), " (", format_sample_count(sites$n_filtered), ")")
    pops <- summarise_sites(site_label, species_label)
    pops$display_site <- paste0(clean_map_label(pops$site_label), " [", clean_map_label(pops$species_label), "; n = ", format_sample_count(pops$n_filtered), "]")
    keep("site_centres", sites)

    species_levels <- sort(unique(d$species_label)); site_levels <- sort(unique(d$site_label))
    site_palette <- complete_map_palette(site_levels, get0("site_colours", ifnotfound = NULL), chroma = 92, luminance = 54)
    species_palette <- complete_map_palette(species_levels, get0("sp_colours", ifnotfound = NULL), chroma = 94, luminance = 52)
    darker <- function(p) stats::setNames(colorspace::darken(unname(p), amount = 0.12), names(p))
    species_shapes <- complete_map_shapes(species_levels, get0("sp_shapes", ifnotfound = NULL))
    species_names <- stats::setNames(clean_map_label(species_levels), species_levels)

    aus_states <- sf::st_transform(if (is.na(sf::st_crs(ozmaps::abs_ste))) sf::st_set_crs(ozmaps::abs_ste, 4283) else ozmaps::abs_ste, 4326)
    keep("aus_states", aus_states)
    limits <- make_map_limits(sites, minimum_span = if (nrow(sites) == 1) max(0.05, map_min_span_deg) else map_min_span_deg)
    limits <- ensure_minimum_map_aspect(limits, map_min_detail_aspect)
    fullspecies <- get0("fullspecies", ifnotfound = NULL)
    study_name <- if (length(fullspecies) == 1L && !is.na(fullspecies) && nzchar(fullspecies)) clean_map_label(fullspecies)
                  else if (length(species_levels) == 1L) clean_map_label(species_levels) else "Genetic sampling"
    plural <- function(n, word) paste0(scales::comma(n), " ", word, ifelse(n == 1, "", "s"))
    note <- paste0(scales::comma(sum(d$n_filtered)), " retained samples; ", plural(nrow(pops), "population"), "; ",
                   plural(nrow(sites), "site"), "; ", plural(length(species_levels), "species/group"))
    text_size <- function(n) if (n <= 20) 3.8 else if (n <= 45) 3.4 else if (n <= 80) 3 else if (n <= 140) 2.6 else 2.25
    size_scale <- ggplot2::scale_size_area(name = "Retained samples", max_size = 7, breaks = scales::breaks_pretty(n = 4))

    # Shared drawing for both maps: connectors, true sites, label dots and labels
    draw_ordered <- function(labels, points, colour_col, palette, size, title, subtitle, caption) {
      layout <- make_ordered_label_column(labels, limits, size)
      lab <- layout$data
      p <- make_map_base(layout$limits, title, paste0(note, subtitle), caption, maximum_aspect = map_ordered_max_aspect) +
        ggplot2::geom_segment(data = lab, ggplot2::aes(long, lat, xend = label_long, yend = label_lat, colour = .data[[colour_col]]),
                              linewidth = 0.34, alpha = 0.76, lineend = "round") +
        points +
        ggplot2::geom_point(data = lab, ggplot2::aes(label_long, label_lat, colour = .data[[colour_col]], fill = .data[[colour_col]]),
                            shape = 21, size = 1.8, stroke = 0.45, show.legend = FALSE) +
        ggplot2::geom_label(data = lab, ggplot2::aes(label_text_long, label_lat, label = display_site, colour = .data[[colour_col]]),
                            hjust = 0, size = size, fill = scales::alpha("white", 0.94), linewidth = 0.18,
                            label.padding = grid::unit(0.11, "lines"), fontface = "bold", show.legend = FALSE) +
        size_scale + ggplot2::theme(legend.position = "bottom")
      list(plot = p, dims = ordered_map_dimensions(layout$limits, nrow(lab)))
    }

    if (wanted[["site"]]) {
      m <- draw_ordered(sites, ggplot2::geom_point(data = sites, ggplot2::aes(long, lat, colour = site_label, fill = site_label, size = plot_n),
                                                    shape = 21, alpha = 0.94, stroke = 0.65),
                        "site_label", site_palette, text_size(nrow(sites)),
                        paste0(study_name, " — all sites, ordered north to south"), ". Labels are aligned for reliable reading.",
                        "Every connector begins at the true site coordinate. Point area represents retained sample count.")
      m$plot <- m$plot + ggplot2::scale_colour_manual(values = darker(site_palette), guide = "none") +
        ggplot2::scale_fill_manual(values = site_palette, guide = "none")
      save_map_plot("Map_02_Sites_ordered_labels", m$plot, m$dims)
    }
    if (wanted[["species"]]) {
      pop_size <- if (nrow(pops) <= 35) 3.4 else if (nrow(pops) <= 70) 2.8 else if (nrow(pops) <= 110) 2.45 else 2.15
      m <- draw_ordered(pops, ggplot2::geom_point(data = d, ggplot2::aes(long, lat, colour = species_label, fill = species_label, shape = species_label, size = plot_n),
                                                   alpha = 0.92, stroke = 0.7),
                        "species_label", species_palette, pop_size,
                        paste0(study_name, " — species/groups and all populations"), ". Each site × group population has its own north-to-south label.",
                        "Connectors lead from true site coordinates to the aligned labels. Labels and connectors match species/group colour.")
      guide <- ggplot2::guide_legend(order = 1, nrow = if (length(species_levels) <= 8) 1 else if (length(species_levels) <= 18) 2 else 3, byrow = TRUE)
      m$plot <- m$plot +
        ggplot2::scale_colour_manual(name = "Species/group", values = darker(species_palette), labels = species_names, guide = guide) +
        ggplot2::scale_fill_manual(name = "Species/group", values = species_palette, labels = species_names, guide = guide) +
        ggplot2::scale_shape_manual(name = "Species/group", values = species_shapes, labels = species_names, guide = guide) +
        ggplot2::theme(legend.box = "vertical", legend.justification = "left")
      m$dims[["height"]] <- min(m$dims[["height"]], max(34, 14 + 0.3 * nrow(pops)))
      save_map_plot("Map_04_Species_ordered_labels", m$plot, m$dims)
    }
    get("saved_map_files", envir = envir)
  }
  result <- tryCatch(draw(), error = function(e) {
    msg <- paste0("MAPS: failed: ", conditionMessage(e))
    if (isTRUE(stop_on_error)) stop(msg, call. = FALSE)
    warning(msg, call. = FALSE); character()
  })
  message("Map section complete: ", length(result), " file(s) saved in ", get0("maps_dir", envir = envir, ifnotfound = "?"))
  invisible(result)
}
