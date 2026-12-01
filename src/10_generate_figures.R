# Reproducible random streams and locale for this standalone script.
RNGkind("L'Ecuyer-CMRG")
set.seed(42)
invisible(Sys.setlocale("LC_TIME", "C"))

# ==============================================================================
# 10_generate_figures.R
#
# Purpose:
#   Generate publication-ready manuscript and supplemental figures into
#   Results/manuscript_figures/ (300 dpi):
#     - Study-map mode: Figure 1 (a, b, and combined)
#     - Main mode: Figures 2–7, 9a, 11, and copies of pre-generated Figures 8,
#       9b (from script 06), S1–S2, and S6–S11 (from scripts 02, 03, 05, 08, 09)
#     - Diagnostics mode: Figures S3–S5 (from script 04 outputs)
#   Figure 10 (1982 historical aerial photograph) is supplied separately.
#
# Usage:
#   Rscript src/10_generate_figures.R [project_root] [out_dir] [analysis_dir] [mode]
#   Modes: all (default), main, study-map, diagnostics.
# ==============================================================================
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[1] else ".", mustWork = TRUE)
OUT_DIR <- if (length(args) >= 2L && nzchar(args[2])) args[2] else file.path(root, "Results/manuscript_figures")
analysis_dir <- if (length(args) >= 3L) args[3] else file.path(root, "Results/spatial_vi_aggregation")
mode <- if (length(args) >= 4L) args[4] else "all"
stopifnot(mode %in% c("all", "main", "study-map", "diagnostics"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUT_DIR <- normalizePath(OUT_DIR, mustWork = TRUE)

generate_aggregation_figures <- function() {
  models <- read.csv(file.path(analysis_dir, "table2_mean_median_models.csv"))
  pixels <- read.csv(file.path(analysis_dir, "table2_pixel_vi.csv"))
  grids <- read.csv(file.path(analysis_dir, "grid_vi_distributions.csv"))
  all_models <- read.csv(file.path(analysis_dir, "mean_median_spatial_models.csv"))
  dates <- sort(unique(models$date))
  indices <- c("NDVI", "EVI")
  colors <- c("pixel_mean" = "#22577A", "pixel_median" = "#B44D16")

  grDevices::png(file.path(OUT_DIR, "Figure_S3_mean_median_SEM.png"),
                 width = 11, height = 8, units = "in", res = 300)
  tryCatch({
    par(mfrow = c(2, 2), mar = c(5, 4.4, 2.6, 0.8), oma = c(1, 0, 3, 0))
    for (sample_name in c("all", "interior")) {
      for (index in indices) {
        rows <- subset(models, VI == index & sample == sample_name)
        lo <- rows$sem_slope - 1.96 * rows$sem_se
        hi <- rows$sem_slope + 1.96 * rows$sem_se
        xpos <- match(rows$date, dates) + ifelse(rows$summary == "pixel_mean", -0.11, 0.11)
        plot(xpos, rows$sem_slope, type = "n", ylim = range(0, lo, hi),
             xaxt = "n", xlab = "", ylab = "VI units per °C",
             main = paste(index, if (sample_name == "all") "All available grids" else "Interior grids"))
        axis(1, at = seq_along(dates), labels = format(as.Date(dates), "%d %b %y"), las = 2, cex.axis = 0.82)
        abline(h = 0, col = "grey60", lty = 2)
        segments(xpos, lo, xpos, hi, col = colors[rows$summary], lwd = 1.5)
        points(xpos, rows$sem_slope, col = colors[rows$summary], pch = 19)
        if (sample_name == "all" && index == "NDVI") {
          legend("topright", c("Mean VI", "Median VI"), col = colors, pch = 19, bty = "n")
        }
      }
    }
    mtext("LST slopes from queen-contiguity spatial error models", outer = TRUE, line = 1, font = 2)
  }, finally = grDevices::dev.off())

  grDevices::png(file.path(OUT_DIR, "Figure_S5_within_grid_VI.png"),
                 width = 15, height = 12, units = "in", res = 300)
  tryCatch({
    par(mfrow = c(3, 4), mar = c(3.8, 3, 2, 0.5), oma = c(1, 3.3, 4, 1))
    # Keep grid positions fixed so dates and indices can be compared directly.
    lookup <- unique(grids[c("id", "eastern")])
    lookup <- lookup[order(!lookup$eastern, lookup$id), ]
    xlimits <- c(0.5, nrow(lookup) + 0.5)
    for (date_value in dates) {
      for (index in indices) {
        px <- subset(pixels, date == date_value & VI == index)
        summary <- subset(grids, date == date_value & VI == index)
        limits <- range(pixels$value[pixels$VI == index])
        xp <- match(px$id, lookup$id)
        xg <- match(summary$id, lookup$id)
        plot(xlimits, limits, type = "n", xaxt = "n", xlab = "", ylab = "",
             main = paste(format(as.Date(date_value), "%d %b %Y"), index))
        axis(1, at = seq_len(nrow(lookup)), labels = lookup$id, las = 2, cex.axis = 0.57)
        abline(v = sum(lookup$eastern) + 0.5, lty = 2, col = "grey55")
        points(xp, px$value, col = grDevices::adjustcolor("grey35", 0.35), pch = 16, cex = 0.5)
        points(xg - 0.12, summary$pixel_mean, col = colors["pixel_mean"], pch = 19, cex = 0.75)
        points(xg + 0.12, summary$pixel_median, col = colors["pixel_median"], pch = 18, cex = 0.8)
      }
    }
    mtext("30 m optical observations within each 120 m grid", outer = TRUE, line = 2.35, font = 2)
    mtext("Gray: pixel values   Blue: mean   Orange: median   Eastern grids are left of the dashed line",
          outer = TRUE, line = 0.85, cex = 0.78)
    mtext("Vegetation index", side = 2, outer = TRUE, line = 1.4)
  }, finally = grDevices::dev.off())

  ndvi <- subset(all_models, VI == "NDVI" & sample == "all" &
                   summary == "pixel_mean" & complete)
  means <- subset(grids, VI == "NDVI")
  by_date <- aggregate(pixel_mean ~ date, means, mean)
  ndvi <- merge(ndvi, by_date, by = "date")
  doy <- as.integer(format(as.Date(ndvi$date), "%j"))
  ramp <- grDevices::hcl.colors(101L, "Viridis")
  range_ndvi <- range(ndvi$pixel_mean)
  mapped_colors <- ramp[1L + round(100 * (ndvi$pixel_mean - range_ndvi[1]) / diff(range_ndvi))]
  grDevices::png(file.path(OUT_DIR, "Figure_S4_yearround_LST_NDVI_correlation.png"),
                 width = 10, height = 5.2, units = "in", res = 300)
  tryCatch({
    par(mar = c(4.4, 4.5, 3, 1))
    plot(doy, ndvi$pearson_r, pch = 19, col = mapped_colors,
         xlab = "Day of year", ylab = "Across-grid Pearson r",
         main = "Year-round correlation between LST and mean NDVI")
    abline(h = 0, col = "grey55", lty = 2)
    ticks <- seq(range_ndvi[1], range_ndvi[2], length.out = 4)
    legend("bottomleft", sprintf("%.2f", ticks), title = "Mean NDVI",
           pch = 19, col = ramp[c(1, 34, 67, 101)], horiz = TRUE, bty = "n")
  }, finally = grDevices::dev.off())
}

if (mode %in% c("all", "diagnostics")) generate_aggregation_figures()
if (mode == "diagnostics") quit(save = "no")

setwd(root)
EASTERN_GRIDS <- c(28L, 34L, 39L, 43L, 47L, 48L)
YEARS <- 2022:2024
PN <- c("mn", "mx", "sos", "rsp", "eos", "rau")

find_input <- function(...) {
  candidates <- c(...)
  found <- candidates[file.exists(candidates)]
  if (!length(found)) stop("Missing input; checked: ", paste(candidates, collapse = ", "))
  found[1]
}

auxiliary_input <- function(name) {
  find_input(file.path("data/input", name))
}

resolve_extracted <- function(name) {
  find_input(file.path("Results/extracted_data", name), file.path("data/input", name))
}

landsat_stack <- function(index) {
  name <- paste0("Landsat_", index, "_Stacked_Upo_2019_2025.tif")
  terra::rast(find_input(file.path("data/RS", name)))
}

generate_study_map <- function() {
  suppressPackageStartupMessages({
    library(sf)
    library(terra)
    library(dplyr)
    library(ggplot2)
    library(grid)
    library(gridExtra)
  })
  OUT_PATH <- file.path(OUT_DIR, "Figure_01_study_area.png")
  # ------------------------------------------------------------------------------
  # 1. Helper: Fetch Esri World Imagery XYZ tiles into EPSG:32652 RGB data.frame
  # ------------------------------------------------------------------------------
  fetch_esri_rgb <- function(xmin_utm, xmax_utm, ymin_utm, ymax_utm, zoom = 14L) {
    box_utm  <- st_as_sfc(st_bbox(c(
      xmin = unname(xmin_utm), ymin = unname(ymin_utm),
      xmax = unname(xmax_utm), ymax = unname(ymax_utm)
    ), crs = 32652))
    box_3857 <- st_bbox(st_transform(box_utm, 3857))

    origin <- 20037508.342789244
    tsize  <- (2 * origin) / (2^zoom)

    tx_min <- floor((box_3857["xmin"] + origin) / tsize)
    tx_max <- floor((box_3857["xmax"] + origin) / tsize)
    ty_min <- floor((origin - box_3857["ymax"]) / tsize)
    ty_max <- floor((origin - box_3857["ymin"]) / tsize)

    tiles <- list()
    k <- 0L
    for (tx in tx_min:tx_max) {
      for (ty in ty_min:ty_max) {
        url <- sprintf("https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/%d/%d/%d",
                       zoom, ty, tx)
        r <- tryCatch(rast(url), error = function(e) NULL)
        if (!is.null(r)) {
          k <- k + 1L
          x0 <- -origin + tx * tsize
          y1 <-  origin - ty * tsize
          ext(r) <- ext(x0, x0 + tsize, y1 - tsize, y1)
          crs(r) <- "EPSG:3857"
          tiles[[k]] <- r
        }
      }
    }
    stopifnot(length(tiles) > 0L)
    mos <- if (length(tiles) == 1L) tiles[[1]] else do.call(terra::merge, tiles)
    mos_utm <- project(mos, "EPSG:32652", method = "bilinear")
    mos_c   <- crop(mos_utm, ext(xmin_utm, xmax_utm, ymin_utm, ymax_utm))

    df <- as.data.frame(mos_c, xy = TRUE, na.rm = TRUE)
    names(df)[3:5] <- c("R", "G", "B")
    df$hex <- rgb(
      pmin(pmax(df$R, 0), 255),
      pmin(pmax(df$G, 0), 255),
      pmin(pmax(df$B, 0), 255),
      maxColorValue = 255
    )
    df
  }

  # Helper: Clean scale bar and north arrow annotations in projected meters
  add_scalebar <- function(x0, y0, length_m, label_txt, bar_h, text_col = "white", text_size = 3.0) {
    half_m <- length_m / 2
    list(
      annotate("rect", xmin = x0,          xmax = x0 + half_m, ymin = y0, ymax = y0 + bar_h, fill = "black", color = "white", linewidth = 0.35),
      annotate("rect", xmin = x0 + half_m, xmax = x0 + length_m, ymin = y0, ymax = y0 + bar_h, fill = "white", color = "black", linewidth = 0.35),
      annotate("text", x = x0,             y = y0 + bar_h * 1.9, label = "0", hjust = 0.5, vjust = 0, size = text_size, color = text_col, fontface = "bold"),
      annotate("text", x = x0 + length_m,  y = y0 + bar_h * 1.9, label = label_txt, hjust = 0.5, vjust = 0, size = text_size, color = text_col, fontface = "bold")
    )
  }

  add_north_arrow <- function(x_c, y_bot, h_m, col = "white", text_size = 3.4) {
    list(
      annotate("segment", x = x_c, xend = x_c, y = y_bot, yend = y_bot + h_m,
               color = col, linewidth = 0.9,
               arrow = arrow(length = unit(0.22, "cm"), type = "closed")),
      annotate("text", x = x_c, y = y_bot + h_m * 1.28, label = "N",
               color = col, fontface = "bold", size = text_size)
    )
  }

  # ------------------------------------------------------------------------------
  # 2. Load all local spatial layers (projected to EPSG:32652)
  # ------------------------------------------------------------------------------
  upo_sf   <- st_read(auxiliary_input("Upo.gpkg"), quiet = TRUE) |> st_transform(32652)
  water_sf <- st_read(auxiliary_input("Upo_water.gpkg"), quiet = TRUE) |> st_transform(32652)
  grid_sf  <- st_read(auxiliary_input("Upo_wetland_grid.gpkg"), quiet = TRUE) |> st_transform(32652) |>
    arrange(id) |>
    mutate(
      sector = case_when(
        id == 24L ~ "Interior vegetated example (ID 24)",
        id == 34L ~ "Eastern example (ID 34)",
        id %in% EASTERN_GRIDS ~ "Other eastern-edge grids (n = 5)",
        TRUE ~ "Other interior grids (n = 33)"
      )
    )
  riv_sf <- st_read(auxiliary_input("Streams.gpkg"),
                    layer = "RiverCenterLine_Topyungchen", quiet = TRUE) |> st_transform(32652)
  ws_sf  <- st_read(auxiliary_input("ChangnyeongWS.gpkg"), quiet = TRUE) |> st_transform(32652)
  wl_csv <- read.csv(auxiliary_input("WaterLevelGaugePoint.csv"), stringsAsFactors = FALSE)
  wl_sf  <- st_as_sf(wl_csv, coords = c("x", "y"), crs = 4326) |> st_transform(32652)
  wr_sf  <- st_read(auxiliary_input("WillowReed_squares_120m.gpkg"), quiet = TRUE) |> st_transform(32652) |>
    arrange(id) |> mutate(label = if_else(id == 51L, "Reed (ID 51)", "Willow (ID 61)"))

  ws_xy <- st_coordinates(ws_sf)
  wl_xy <- st_coordinates(wl_sf)
  wr_xy <- st_coordinates(st_centroid(wr_sf))

  # ------------------------------------------------------------------------------
  # 3. Fetch satellite basemaps (Panel A: zoom 14; Panel B: zoom 16)
  # ------------------------------------------------------------------------------
  ext_a <- c(xmin = 442400, xmax = 453700, ymin = 3930000, ymax = 3937600)
  ext_b <- c(xmin = 446000, xmax = 448400, ymin = 3933600, ymax = 3935550)

  cat("Fetching Esri World Imagery tiles for Panel A (zoom 14) and Panel B (zoom 16)...\n")
  rgb_a <- fetch_esri_rgb(ext_a["xmin"], ext_a["xmax"], ext_a["ymin"], ext_a["ymax"], zoom = 14L)
  rgb_b <- fetch_esri_rgb(ext_b["xmin"], ext_b["xmax"], ext_b["ymin"], ext_b["ymax"], zoom = 16L)

  # Zoom-box polygon on Panel A
  zoom_box_sf <- st_as_sfc(st_bbox(ext_b, crs = 32652))

  # ------------------------------------------------------------------------------
  # 4. Panel C: Korean Peninsula Locator Inset (Natural Earth 50m, EPSG:32652)
  # ------------------------------------------------------------------------------
  cat("Fetching Natural Earth 50m boundaries for Korean Peninsula inset...\n")
  ne_url <- "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_50m_admin_0_countries.geojson"
  world  <- st_read(ne_url, quiet = TRUE)
  kor_sf <- world |>
    filter(ADMIN %in% c("South Korea", "North Korea")) |>
    st_transform(32652)
  upo_pt_sf <- st_centroid(st_geometry(water_sf))
  upo_pt_xy <- st_coordinates(upo_pt_sf)

  # Inset extent in EPSG:32652 covering South Korea + southern North Korea
  ins_x <- c(100000, 620000)
  ins_y <- c(3640000, 4340000)

  p_inset <- ggplot() +
    geom_sf(data = kor_sf, fill = "grey88", color = "grey35", linewidth = 0.35) +
    geom_sf(data = upo_pt_sf, color = "#E74C3C", fill = "#E74C3C", shape = 23, size = 2.6, stroke = 0.6) +
    annotate("segment", x = upo_pt_xy[1] + 15000, y = upo_pt_xy[2] - 10000,
             xend = 505000, yend = 3850000, color = "#C0392B", linewidth = 0.45) +
    annotate("text", x = 515000, y = 3805000,
             label = "Upo\nWetland", size = 2.4, fontface = "bold", color = "#C0392B", hjust = 0.5, lineheight = 0.9) +
    # Scale bar (200 km) & North arrow inside Korean Peninsula inset (Figure 1a)
    add_scalebar(x0 = 135000, y0 = 3685000, length_m = 200000, label_txt = "200 km",
                 bar_h = 14000, text_col = "grey15", text_size = 2.3) +
    add_north_arrow(x_c = 560000, y_bot = 4215000, h_m = 65000, col = "grey15", text_size = 2.8) +
    coord_sf(xlim = ins_x, ylim = ins_y, expand = FALSE, datum = st_crs(4326)) +
    theme_void() +
    theme(
      panel.background = element_rect(fill = "#D6EAF8", color = "black", linewidth = 0.7),
      plot.margin = margin(1, 1, 1, 1)
    )

  # ------------------------------------------------------------------------------
  # 5. Panel A: Regional Study Area Map
  # ------------------------------------------------------------------------------
  p_a <- ggplot() +
    geom_raster(data = rgb_a, aes(x, y, fill = hex)) +
    scale_fill_identity() +
    geom_sf(data = riv_sf, color = "#5DADE2", linewidth = 0.6, alpha = 0.85) +
    geom_sf(data = upo_sf, fill = NA, color = "#E74C3C", linewidth = 0.9) +
    geom_sf(data = water_sf, fill = NA, color = "white", linewidth = 0.7) +
    geom_sf(data = zoom_box_sf, fill = NA, color = "#F4D03F", linewidth = 0.85, linetype = 2) +
    # Blue inflow arrow from Topyeongcheon Stream (Figure 1a)
    annotate("segment", x = 449600, y = 3934850, xend = 448000, yend = 3934920,
             color = "#00BFFF", linewidth = 1.6,
             arrow = arrow(length = unit(0.28, "cm"), type = "closed")) +
    annotate("label", x = 449600, y = 3935350, label = "Topyeongcheon\ninflow",
             size = 2.7, fontface = "bold", color = "#003366", fill = alpha("white", 0.85),
             linewidth = 0.25, lineheight = 0.9) +
    # Outflow arrow toward SW water-level station
    annotate("segment", x = 445600, y = 3933300, xend = 444550, yend = 3932100,
             color = "#85C1E9", linewidth = 1.2,
             arrow = arrow(length = unit(0.22, "cm"), type = "closed")) +
    annotate("text", x = 445450, y = 3932350, label = "Outflow", size = 2.6, fontface = "bold", color = "white") +
    # Weather station (white circle) & Water-level station (yellow circle)
    annotate("point", x = ws_xy[1], y = ws_xy[2], shape = 21, size = 4.2, fill = "white", color = "black", stroke = 1.0) +
    annotate("label", x = ws_xy[1] - 250, y = ws_xy[2] - 620, label = "Changnyeong AWS\n(Station 919)",
             size = 2.6, fontface = "bold", fill = alpha("white", 0.88), linewidth = 0.25, hjust = 0.75, lineheight = 0.9) +
    annotate("point", x = wl_xy[1], y = wl_xy[2], shape = 21, size = 4.2, fill = "#F4D03F", color = "black", stroke = 1.0) +
    annotate("label", x = wl_xy[1] + 240, y = wl_xy[2] + 580, label = "Outlet water-level\nstation",
             size = 2.6, fontface = "bold", fill = alpha("#FEF9E7", 0.92), linewidth = 0.25, hjust = 0, lineheight = 0.9) +
    # Panel B box label
    annotate("text", x = ext_b["xmin"], y = ext_b["ymax"] + 230, label = "Inset (b)",
             color = "#F4D03F", fontface = "bold", size = 3.0, hjust = 0) +
    # Scale bar (2 km) & North arrow on main map
    add_scalebar(x0 = 442900, y0 = 3936800, length_m = 2000, label_txt = "2 km",
                 bar_h = 160, text_col = "white", text_size = 3.0) +
    add_north_arrow(x_c = 443150, y_bot = 3935500, h_m = 650, col = "white", text_size = 3.6) +
    # Embed Korean Peninsula locator inset in upper-right corner
    annotation_custom(
      grob = ggplotGrob(p_inset),
      xmin = 450350, xmax = 453550, ymin = 3934850, ymax = 3937480
    ) +
    coord_sf(xlim = c(ext_a["xmin"], ext_a["xmax"]), ylim = c(ext_a["ymin"], ext_a["ymax"]),
             expand = FALSE, datum = st_crs(4326)) +
    theme_bw() +
    theme(
      axis.text = element_text(size = 8.5),
      plot.title = element_text(size = 11, face = "bold"),
      plot.subtitle = element_text(size = 8.5),
      plot.margin = margin(5, 8, 5, 5)
    ) +
    labs(
      title = "(a) Upo Wetland study region and monitoring stations",
      subtitle = "Red: wetland boundary; white: main water body; yellow dashed box: inset (b) | CRS: WGS 84 / UTM 52N (EPSG:32652)",
      x = NULL, y = NULL
    )

  # ------------------------------------------------------------------------------
  # 6. Panel B: High-Resolution Zoomed Inset of 40 x 120 m Sampling Grids
  # ------------------------------------------------------------------------------
  grid_centroids <- st_coordinates(st_centroid(st_geometry(grid_sf)))
  grid_lab_df <- tibble(id = grid_sf$id, x = grid_centroids[, 1], y = grid_centroids[, 2],
                        highlight = grid_sf$id %in% c(24L, 34L))

  p_b <- ggplot() +
    geom_raster(data = rgb_b, aes(x, y, fill = hex)) +
    scale_fill_identity() +
    geom_sf(data = riv_sf, color = "#5DADE2", linewidth = 0.7, alpha = 0.8) +
    geom_sf(data = water_sf, fill = NA, color = "white", linewidth = 0.8) +
    # All 40 x 120 m grids
    geom_sf(data = filter(grid_sf, !(id %in% EASTERN_GRIDS)),
            fill = alpha("white", 0.14), color = "white", linewidth = 0.35) +
    # 6 eastern-edge grids (distinct cyan outline)
    geom_sf(data = filter(grid_sf, id %in% EASTERN_GRIDS, id != 34L),
            fill = alpha("#3498DB", 0.28), color = "#00E5FF", linewidth = 0.7) +
    # Highlighted illustrative grids: Grid ID 24 (orange) and Grid ID 34 (deep blue) (Figure 1b)
    geom_sf(data = filter(grid_sf, id == 24L),
            fill = alpha("#F39C12", 0.65), color = "#FFD700", linewidth = 1.2) +
    geom_sf(data = filter(grid_sf, id == 34L),
            fill = alpha("#1B4F72", 0.78), color = "#00E5FF", linewidth = 1.2) +
    # Grid ID numbers
    geom_text(data = grid_lab_df, aes(x, y, label = id),
              color = "white", size = 2.4, fontface = "bold") +
    # Direct callouts for ID 24 and ID 34
    annotate("segment", x = 446970, y = 3934410, xend = 446400, yend = 3935180,
             color = "#FFD700", linewidth = 0.8) +
    annotate("label", x = 446380, y = 3935240, label = "ID 24: Interior\nvegetated example",
             size = 2.6, fontface = "bold", color = "#7E5109", fill = alpha("#FEF5E7", 0.92),
             linewidth = 0.3, hjust = 0.3, lineheight = 0.9) +
    annotate("segment", x = 447450, y = 3934530, xend = 447920, yend = 3934400,
             color = "#00E5FF", linewidth = 0.8) +
    annotate("label", x = 447920, y = 3934350, label = "ID 34: Eastern\nexample",
             size = 2.6, fontface = "bold", color = "#154360", fill = alpha("#EBF5FB", 0.92),
             linewidth = 0.3, hjust = 0.45, lineheight = 0.9) +
    # Terrestrial reference points (Common Reeds ID 51, Willow ID 61)
    geom_sf(data = wr_sf, fill = "#2ECC71", color = "black", alpha = 0.55, linewidth = 0.5, inherit.aes = FALSE) +
    annotate("label", x = wr_xy[1, 1] - 40, y = wr_xy[1, 2] + 105, label = "Reed (ID 51)",
             size = 2.4, fontface = "bold", fill = alpha("white", 0.88), linewidth = 0.2, hjust = 0.5) +
    annotate("label", x = wr_xy[2, 1] + 40, y = wr_xy[2, 2] + 95, label = "Willow (ID 61)",
             size = 2.4, fontface = "bold", fill = alpha("white", 0.88), linewidth = 0.2, hjust = 0.35) +
    # Blue inflow arrow from Topyeongcheon Stream (cleanly below Reed point)
    annotate("segment", x = 448250, y = 3934790, xend = 447660, yend = 3934945,
             color = "#00BFFF", linewidth = 1.5,
             arrow = arrow(length = unit(0.26, "cm"), type = "closed")) +
    annotate("text", x = 448010, y = 3934730, label = "Inflow", color = "#00E5FF", fontface = "bold", size = 2.9) +
    # Scale bar (500 m) & North arrow on zoomed inset
    add_scalebar(x0 = 446120, y0 = 3933720, length_m = 500, label_txt = "500 m",
                 bar_h = 38, text_col = "white", text_size = 2.9) +
    add_north_arrow(x_c = 448220, y_bot = 3933720, h_m = 160, col = "white", text_size = 3.4) +
    coord_sf(xlim = c(ext_b["xmin"], ext_b["xmax"]), ylim = c(ext_b["ymin"], ext_b["ymax"]),
             expand = FALSE, datum = st_crs(4326)) +
    theme_bw() +
    theme(
      axis.text = element_text(size = 8.5),
      plot.title = element_text(size = 11, face = "bold"),
      plot.subtitle = element_text(size = 8.5),
      plot.margin = margin(5, 16, 5, 5)
    ) +
    labs(
      title = "(b) Forty 120 m sampling grids and terrestrial reference sites",
      subtitle = "Cyan borders: 6 eastern-edge grids (IDs 28, 34, 39, 43, 47, 48); green squares: terrestrial reference areas",
      x = NULL, y = NULL
    )

  # ------------------------------------------------------------------------------
  # 7. Combine Panels A & B cleanly and export at 300 dpi
  # ------------------------------------------------------------------------------
  footer_grob <- textGrob(
    "Basemap: Esri World Imagery; Locator map: Natural Earth (1:50m). Geographic graticules referenced to WGS 84; analysis projection: WGS 84 / UTM Zone 52N (EPSG:32652).",
    gp = gpar(fontsize = 8.2, col = "grey30")
  )

  combined <- arrangeGrob(
    arrangeGrob(p_a, p_b, ncol = 2, widths = c(1.18, 1.0)),
    footer_grob,
    nrow = 2, heights = c(1, 0.045)
  )

  ggsave(OUT_PATH, combined, width = 14.5, height = 6.8, dpi = 300, bg = "white")
  cat("Saved", normalizePath(OUT_PATH), "\n")
  panel_a_path <- file.path(OUT_DIR, "Figure_01a_study_region.png")
  panel_b_path <- file.path(OUT_DIR, "Figure_01b_sampling_grids.png")
  ggsave(panel_a_path, p_a + labs(caption = "Basemap: Esri World Imagery; locator: Natural Earth. CRS: WGS 84 / UTM 52N."), width = 8.5, height = 7, dpi = 300, bg = "white")
  ggsave(panel_b_path, p_b + labs(caption = "Basemap: Esri World Imagery. CRS: WGS 84 / UTM 52N."), width = 8.5, height = 7, dpi = 300, bg = "white")
  cat("Saved separate panels:", panel_a_path, panel_b_path, "\n")
}

generate_main_figures <- function() {
  suppressPackageStartupMessages({
    library(sf)
    library(terra)
    library(dplyr)
    library(tidyr)
    library(purrr)
    library(tibble)
    library(lubridate)
    library(phenofit)
    library(ggplot2)
  })
  # ------------------------------------------------------------------------------
  # Figure 2: Monthly Precipitation & Air Temperature (OBS_AWS_919 + Daily Precip)
  # ------------------------------------------------------------------------------
  hourly_files <- auxiliary_input("OBS_AWS_919_2022_2024.csv")
  aws_hourly <- map_dfr(hourly_files, function(f) {
    raw <- read.csv(f, colClasses = c("integer", "NULL", "character", "numeric"), stringsAsFactors = FALSE, check.names = FALSE)
    tibble(
      datetime = as.POSIXct(raw$date_time, format = "%m/%d/%Y %H:%M", tz = "Asia/Seoul"),
      temp_C   = as.numeric(raw$temp)
    )
  }) |>
    mutate(date = as.Date(datetime, tz = "Asia/Seoul"), year = year(date), month = month(date), hour = hour(datetime))

  daily_files <- auxiliary_input("SURFACE_AWS_919_DAY_2022_2024.csv")
  aws_precip <- map_dfr(daily_files, function(f) {
    raw <- read.csv(f, fileEncoding = "CP949", stringsAsFactors = FALSE, check.names = FALSE)
    tibble(date = as.Date(raw$date, format = "%m/%d/%Y"), year = year(date), month = month(date), precip_mm = as.numeric(raw$precp))
  })

  monthly_temp <- aws_hourly |>
    group_by(year, month) |>
    summarise(
      Tair_mean = mean(temp_C, na.rm = TRUE),
      Tair_11h  = mean(temp_C[hour == 11L], na.rm = TRUE),
      .groups = "drop"
    )

  monthly_wx <- aws_precip |>
    group_by(year, month) |>
    summarise(precip_mm = sum(precip_mm, na.rm = TRUE), .groups = "drop") |>
    left_join(monthly_temp, by = c("year", "month")) |>
    mutate(ym = as.Date(sprintf("%04d-%02d-15", year, month)))

  scale_fac <- 12  # 12 mm precipitation per 1 °C on dual axis
  p_fig2 <- ggplot(monthly_wx, aes(x = ym)) +
    geom_col(aes(y = precip_mm, fill = "Monthly precipitation"), width = 22, alpha = 0.75) +
    geom_line(aes(y = Tair_mean * scale_fac, color = "Daily mean air temperature"), linewidth = 0.9) +
    geom_point(aes(y = Tair_mean * scale_fac, color = "Daily mean air temperature"), size = 1.8) +
    geom_line(aes(y = Tair_11h * scale_fac, color = "11:00 KST air temperature"), linewidth = 0.8, linetype = 2) +
    scale_x_date(date_breaks = "3 months", date_labels = "%Y-%m") +
    scale_y_continuous(
      name = "Monthly precipitation (mm)",
      sec.axis = sec_axis(~ . / scale_fac, name = "Monthly mean air temperature (°C)")
    ) +
    scale_fill_manual(values = c("Monthly precipitation" = "#5B9BD5"), name = NULL) +
    scale_color_manual(
      values = c("Daily mean air temperature" = "#C0392B", "11:00 KST air temperature" = "#E67E22"),
      name = NULL
    ) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "bottom"
    ) +
    labs(
      title = "Monthly Precipitation and Air Temperature at Changnyeong AWS (2022–2024)",
      x = NULL
    )
  ggsave(file.path(OUT_DIR, "Figure_02_weather.png"), p_fig2, width = 10.5, height = 5.2, dpi = 300, bg = "white")
  cat("Saved Figure_02_weather.png\n")

  # ------------------------------------------------------------------------------
  # Figure 3: Daily Water Level at Topyeongcheon Outlet (2022–2024)
  # ------------------------------------------------------------------------------
  wl_raw <- read.csv(auxiliary_input("river_water_level.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  wl <- tibble(
    date      = as.Date(wl_raw$date, format = "%m/%d/%Y"),
    year      = as.integer(wl_raw$year),
    wl_mean_m = as.numeric(wl_raw$mean_water_level),
    wl_max_m  = as.numeric(wl_raw$max_water_level)
  ) |>
    filter(year %in% YEARS) |>
    arrange(date)

  p_fig3 <- ggplot(wl, aes(date, wl_mean_m)) +
    geom_ribbon(aes(ymin = wl_mean_m, ymax = wl_max_m), fill = "#85C1E9", alpha = 0.5) +
    geom_line(color = "#1F618D", linewidth = 0.7) +
    geom_vline(xintercept = as.Date("2023-08-10"), linetype = 2, color = "firebrick", linewidth = 0.7) +
    annotate("text", x = as.Date("2023-08-22"), y = 8.8,
             label = "Typhoon Khanun\n(Aug 9–11, 2023;\npeak 9.20 m)", hjust = 0, size = 3.2, color = "firebrick") +
    scale_x_date(date_breaks = "3 months", date_labels = "%Y-%m") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(
      title = "Daily Water Level at the Upo Wetland Outlet (Topyeongcheon Stream, 2022–2024)",
      subtitle = "Solid line: daily mean water level; shaded band: daily maximum water level",
      x = NULL, y = "Water level (m)"
    )
  ggsave(file.path(OUT_DIR, "Figure_03_water_level.png"), p_fig3, width = 10.5, height = 4.6, dpi = 300, bg = "white")
  cat("Saved Figure_03_water_level.png\n")

  # ------------------------------------------------------------------------------
  # Figures 4, 5, 6: Spatial NDVI Variation (2022, 2023, 2024; 30 m C2 L2SP)
  # ------------------------------------------------------------------------------
  ndvi_tif <- "data/RS/Landsat_NDVI_Stacked_Upo_2019_2025.tif"
  if (file.exists(ndvi_tif)) {
    water_sf <- st_read(auxiliary_input("Upo_water.gpkg"), quiet = TRUE)
    grid_sf  <- st_read(auxiliary_input("Upo_wetland_grid.gpkg"), quiet = TRUE) |> arrange(id)
    ndvi_r   <- landsat_stack("NDVI")
    r_dates  <- as.Date(substr(names(ndvi_r), 2, 9), format = "%Y%m%d")

    # Crop extent around Upo_water
    wb <- st_bbox(water_sf)
    crop_ext <- ext(wb["xmin"] - 120, wb["xmax"] + 120, wb["ymin"] - 120, wb["ymax"] + 120)

    plot_ndvi_panels <- function(date_vec, fig_title, out_file) {
      df_all <- map_dfr(date_vec, function(dt_str) {
        idx <- which(r_dates == as.Date(dt_str))[1]
        stopifnot(length(idx) == 1L && !is.na(idx))
        r_sub <- crop(ndvi_r[[idx]], crop_ext) / 10000
        r_sub <- clamp(r_sub, lower = -0.2, upper = 0.9)
        d <- as.data.frame(r_sub, xy = TRUE, na.rm = FALSE)
        names(d)[3] <- "NDVI"
        d$date_label <- dt_str
        d
      }) |>
        mutate(date_label = factor(date_label, levels = date_vec))

      p <- ggplot() +
        geom_raster(data = df_all, aes(x, y, fill = NDVI)) +
        geom_sf(data = water_sf, fill = NA, color = "black", linewidth = 0.45) +
        geom_sf(data = st_union(grid_sf), fill = NA, color = "white", linewidth = 0.5, linetype = 2) +
        facet_wrap(~ date_label, nrow = 1) +
        scale_fill_gradientn(
          colors = c("#2166AC", "#67A9CF", "#F7F7F7", "#A6D96A", "#1A9641", "#00441B"),
          limits = c(-0.2, 0.9), na.value = "grey85", name = "NDVI"
        ) +
        coord_sf(xlim = c(wb["xmin"] - 80, wb["xmax"] + 80), ylim = c(wb["ymin"] - 80, wb["ymax"] + 80), expand = FALSE) +
        theme_bw() +
        theme(
          axis.text = element_blank(), axis.ticks = element_blank(),
          legend.position = "bottom", legend.key.width = unit(1.6, "cm")
        ) +
        labs(title = fig_title, subtitle = "Black outline: Upo main water body; dashed white outline: 40-grid study area (EPSG:32652)", x = NULL, y = NULL)
      ggsave(file.path(OUT_DIR, out_file), p, width = 12, height = 4.8, dpi = 300, bg = "white")
      cat("Saved", out_file, "\n")
    }

    plot_ndvi_panels(c("2022-07-25", "2022-08-25", "2022-10-20"), "Spatial Variation in Landsat 30 m NDVI During 2022", "Figure_04_NDVI_2022.png")
    plot_ndvi_panels(c("2023-07-27", "2023-08-12", "2023-08-20", "2023-09-29"), "Spatial Variation in Landsat 30 m NDVI During 2023 (Pre- and Post-Typhoon Khanun)", "Figure_05_NDVI_2023.png")
    plot_ndvi_panels(c("2024-07-30", "2024-08-23", "2024-09-23"), "Spatial Variation in Landsat 30 m NDVI During 2024", "Figure_06_NDVI_2024.png")
  } else {
    message("Skipping Figures 4–6: data/RS/Landsat_NDVI_Stacked_Upo_2019_2025.tif not found. Re-export with src/Landsat_VIs_LST_Upo.js to regenerate these maps.")
  }

  # ------------------------------------------------------------------------------
  # Figure 7: Landsat LST vs. NDVI & EVI (shared x-axis 32.5–40.0 C, neutral labels; Section 2.1 & 3.4)
  # ------------------------------------------------------------------------------
  df_grid <- read.csv(resolve_extracted("VI_LST_grid_120m.csv"), stringsAsFactors = FALSE) |>
    mutate(
      date  = as.Date(date), year = year(date), DOY = yday(date),
      NDVI  = if_else(n_ndvi == 16L, ndvi / 10000, NA_real_),
      EVI   = if_else(n_evi  == 16L, evi  / 10000, NA_real_),
      LST_C = if_else(n_lst  == 16L, kelvin - 273.15, NA_real_)
    )

  fig7_dates <- as.Date(c("2022-07-25", "2023-07-27", "2024-07-30"))
  f7_df <- df_grid |>
    filter(date %in% fig7_dates, is.finite(LST_C)) |>
    pivot_longer(c(NDVI, EVI), names_to = "VI", values_to = "value") |>
    filter(is.finite(value)) |>
    mutate(
      date_lab = format(date, "%Y-%m-%d"),
      point_type = case_when(
        id == 24L ~ "Interior vegetated example (ID 24)",
        id == 34L ~ "Eastern example (ID 34)",
        id %in% EASTERN_GRIDS ~ "Other eastern-edge grids (n = 5)",
        TRUE ~ "Other interior grids (n = 33)"
      ),
      point_type = factor(point_type, levels = c(
        "Other interior grids (n = 33)",
        "Other eastern-edge grids (n = 5)",
        "Interior vegetated example (ID 24)",
        "Eastern example (ID 34)"
      ))
    )

  p_fig7 <- ggplot(f7_df, aes(LST_C, value)) +
    geom_smooth(method = "lm", se = TRUE, color = "grey30", fill = "grey80", linewidth = 0.65) +
    geom_point(aes(color = point_type, shape = point_type, size = point_type), alpha = 0.9) +
    scale_color_manual(values = c(
      "Other interior grids (n = 33)"      = "grey55",
      "Other eastern-edge grids (n = 5)"   = "#2E86C1",
      "Interior vegetated example (ID 24)" = "#D35400",
      "Eastern example (ID 34)" = "#1B4F72"
    ), name = NULL) +
    scale_shape_manual(values = c(
      "Other interior grids (n = 33)"      = 16,
      "Other eastern-edge grids (n = 5)"   = 17,
      "Interior vegetated example (ID 24)" = 16,
      "Eastern example (ID 34)" = 17
    ), name = NULL) +
    scale_size_manual(values = c(
      "Other interior grids (n = 33)"      = 2.0,
      "Other eastern-edge grids (n = 5)"   = 2.6,
      "Interior vegetated example (ID 24)" = 3.2,
      "Eastern example (ID 34)" = 3.4
    ), name = NULL) +
    scale_x_continuous(limits = c(32.5, 40.0), breaks = seq(33, 40, by = 1)) +
    facet_grid(VI ~ date_lab) +
    theme_bw() +
    theme(legend.position = "bottom") +
    guides(color = guide_legend(nrow = 2)) +
    labs(
      title = "Relationship Between Landsat Radiometric Surface Temperature (LST) and Vegetation Indices",
      subtitle = "Common x-axis scale (32.5–40.0 °C) highlights the ~3–4 °C interannual surface-temperature shift in July 2024",
      x = "Landsat radiometric surface temperature, LST (°C)",
      y = "Vegetation index value"
    )
  ggsave(file.path(OUT_DIR, "Figure_07_LST_vs_VI.png"), p_fig7, width = 10.5, height = 6.5, dpi = 300, bg = "white")
  cat("Saved Figure_07_LST_vs_VI.png\n")

  # ------------------------------------------------------------------------------
  # Figure 8: M4 Phenology Metrics (copied from Results/phenology_no_fit_cutoff/
  # generated by src/06_phenology_analysis.R; see copy block below)
  # ------------------------------------------------------------------------------

  # ------------------------------------------------------------------------------
  # Figure 9: Contrasting Illustrative Grids (ID 24 & ID 34, M4 + Harmonic LST)
  # ------------------------------------------------------------------------------
  pred120 <- read.csv("Results/phenology_M4_120m/pred_M4.csv", stringsAsFactors = FALSE) |>
    filter(id %in% c(24L, 34L))
  obs120  <- df_grid |>
    filter(id %in% c(24L, 34L), year %in% YEARS)
  harm_df <- read.csv("Results/weather_and_ancillary_analyses/06_harmonic_temperature_models.csv", stringsAsFactors = FALSE) |>
    filter(series == "Landsat_LST", id %in% c("24", "34")) |>
    mutate(id = as.integer(id))

  harm_curves <- harm_df |>
    pmap_dfr(function(series, id, year, n, a0, a1, b1, ...) {
      t_seq <- seq(1, 365, by = 1)
      tibble(id = id, year = year, DOY = t_seq, LST_fit = a0 + a1 * sin(2 * pi * t_seq / 365) + b1 * cos(2 * pi * t_seq / 365))
    }) |>
    mutate(grid_lab = if_else(id == 24L, "Interior vegetated example (Grid ID 24)", "Eastern example (Grid ID 34)"))

  pred_f9 <- pred120 |>
    mutate(grid_lab = if_else(id == 24L, "Interior vegetated example (Grid ID 24)", "Eastern example (Grid ID 34)"))
  obs_f9  <- obs120 |>
    mutate(grid_lab = if_else(id == 24L, "Interior vegetated example (Grid ID 24)", "Eastern example (Grid ID 34)"))

  lst_scale <- 40  # 40 °C mapped to 1.0 VI on dual y-axis
  p_fig9 <- ggplot() +
    geom_point(data = filter(obs_f9, is.finite(EVI)),   aes(DOY, EVI,          color = "EVI"),  size = 1.4, alpha = 0.65) +
    geom_point(data = filter(obs_f9, is.finite(NDVI)),  aes(DOY, NDVI,         color = "NDVI"), size = 1.4, alpha = 0.65) +
    geom_point(data = filter(obs_f9, is.finite(LST_C)), aes(DOY, LST_C / lst_scale, color = "Landsat LST"), size = 1.3, alpha = 0.55) +
    geom_line(data = filter(pred_f9, VI == "EVI"),  aes(DOY, fitted, color = "EVI"),  linewidth = 0.9) +
    geom_line(data = filter(pred_f9, VI == "NDVI"), aes(DOY, fitted, color = "NDVI"), linewidth = 0.9) +
    geom_line(data = harm_curves, aes(DOY, LST_fit / lst_scale, color = "Landsat LST"), linewidth = 0.85, linetype = 2) +
    scale_y_continuous(
      name = "Vegetation index (NDVI / EVI)",
      limits = c(-0.35, 1.0),
      sec.axis = sec_axis(~ . * lst_scale, name = "Landsat surface temperature, LST (°C)")
    ) +
    scale_color_manual(values = c("EVI" = "#2E86C1", "NDVI" = "#27AE60", "Landsat LST" = "#C0392B"), breaks = c("EVI", "NDVI", "Landsat LST"), name = NULL) +
    facet_grid(grid_lab ~ year) +
    theme_bw() +
    theme(legend.position = "bottom") +
    labs(
      title = "Fitted M4 Phenology Curves and Harmonic Surface Temperature for Two Illustrative Grids (2022–2024)",
      x = "Day of year (DOY)"
    )
  ggsave(file.path(OUT_DIR, "Figure_09_example_phenology.png"), p_fig9, width = 11.5, height = 6.8, dpi = 300, bg = "white")
  cat("Saved Figure_09_example_phenology.png\n")

  # Figure 9b: 30 m Spatial Maps of EVI Phenology & R^2 (copied from
  # Results/phenology_no_fit_cutoff/ generated by src/06_phenology_analysis.R)

  # ------------------------------------------------------------------------------
  # Figure 11: Terrestrial Vegetation Phenology (Common Reeds & Willow, C2 L2SP)
  # ------------------------------------------------------------------------------
  rs_fig11 <- file.path("data/RS", c(
    "Landsat_NDVI_Stacked_Upo_2019_2025.tif",
    "Landsat_EVI_Stacked_Upo_2019_2025.tif",
    "Landsat_LST_Stacked_Upo_2019_2025.tif"
  ))
  if (all(file.exists(rs_fig11))) {
    if (!exists("ndvi_r")) {
      ndvi_r  <- landsat_stack("NDVI")
      r_dates <- as.Date(substr(names(ndvi_r), 2, 9), format = "%Y%m%d")
    }
    wr_pts <- st_read(auxiliary_input("WillowReed_squares_120m.gpkg"), quiet = TRUE)
    evi_r  <- landsat_stack("EVI")
    lst_r  <- landsat_stack("LST")
    keep_l <- which(year(r_dates) %in% YEARS)

    ex_n <- terra::extract(ndvi_r[[keep_l]], vect(wr_pts), fun = mean, na.rm = TRUE)[, -1, drop = FALSE]
    ex_e <- terra::extract(evi_r[[keep_l]],  vect(wr_pts), fun = mean, na.rm = TRUE)[, -1, drop = FALSE]
    ex_l <- terra::extract(lst_r[[keep_l]],  vect(wr_pts), fun = mean, na.rm = TRUE)[, -1, drop = FALSE]

    wr_obs <- map_dfr(seq_len(nrow(wr_pts)), function(i) {
      tibble(
        id    = wr_pts$id[i],
        Veg   = if_else(wr_pts$id[i] == 51L, "Phragmites australis grassland (ID 51)", "Salix spp. willow stand (ID 61)"),
        date  = r_dates[keep_l],
        year  = year(r_dates[keep_l]),
        DOY   = yday(r_dates[keep_l]),
        NDVI  = as.numeric(ex_n[i, ]) / 10000,
        EVI   = as.numeric(ex_e[i, ]) / 10000,
        LST_C = as.numeric(ex_l[i, ]) / 100
      )
    })

    wr_curves <- expand_grid(id = wr_pts$id, year = YEARS) |>
      pmap_dfr(function(id, year) {
        sub <- wr_obs |> filter(.data$id == .env$id, .data$year == .env$year) |> arrange(DOY)
        veg_nm <- unique(sub$Veg)[1]
        tout <- seq(1, 365, by = 1)
        # Fit NDVI, EVI, and harmonic LST
        sn <- sub |> filter(is.finite(NDVI))
        se <- sub |> filter(is.finite(EVI))
        sl <- sub |> filter(is.finite(LST_C))
        cf_n <- FitDL.Beck(y = sn$NDVI, t = sn$DOY, tout = tout, w = rep(1, nrow(sn)), method = "nlminb", iters = 1L)$par["nlminb", PN]
        cf_e <- FitDL.Beck(y = se$EVI,  t = se$DOY, tout = tout, w = rep(1, nrow(se)), method = "nlminb", iters = 1L)$par["nlminb", PN]
        hm   <- coef(lm(LST_C ~ sin(2 * pi * DOY / 365) + cos(2 * pi * DOY / 365), data = sl))
        tibble(
          id = id, Veg = veg_nm, year = year, DOY = tout,
          NDVI_fit = doubleLog.Beck(cf_n, tout),
          EVI_fit  = doubleLog.Beck(cf_e, tout),
          LST_fit  = hm[1] + hm[2] * sin(2 * pi * tout / 365) + hm[3] * cos(2 * pi * tout / 365)
        )
      })

    p_fig11 <- ggplot() +
      geom_point(data = filter(wr_obs, is.finite(EVI)),   aes(DOY, EVI,          color = "EVI"),  size = 1.4, alpha = 0.65) +
      geom_point(data = filter(wr_obs, is.finite(NDVI)),  aes(DOY, NDVI,         color = "NDVI"), size = 1.4, alpha = 0.65) +
      geom_point(data = filter(wr_obs, is.finite(LST_C)), aes(DOY, LST_C / lst_scale, color = "Landsat LST"), size = 1.3, alpha = 0.55) +
      geom_line(data = wr_curves, aes(DOY, EVI_fit,  color = "EVI"),  linewidth = 0.9) +
      geom_line(data = wr_curves, aes(DOY, NDVI_fit, color = "NDVI"), linewidth = 0.9) +
      geom_line(data = wr_curves, aes(DOY, LST_fit / lst_scale, color = "Landsat LST"), linewidth = 0.85, linetype = 2) +
      scale_y_continuous(
        name = "Vegetation index (NDVI / EVI)",
        limits = c(-0.15, 1.0),
        sec.axis = sec_axis(~ . * lst_scale, name = "Landsat surface temperature, LST (°C)")
      ) +
      scale_color_manual(values = c("EVI" = "#2E86C1", "NDVI" = "#27AE60", "Landsat LST" = "#C0392B"), breaks = c("EVI", "NDVI", "Landsat LST"), name = NULL) +
      facet_grid(Veg ~ year) +
      theme_bw() +
      theme(legend.position = "bottom") +
      labs(
        title = "Phenology Curves of Terrestrial Wetland Vegetation (Common Reeds and Willow, 2022–2024)",
        x = "Day of year (DOY)"
      )
    ggsave(file.path(OUT_DIR, "Figure_11_terrestrial_comparison.png"), p_fig11, width = 11.5, height = 6.8, dpi = 300, bg = "white")
    cat("Saved Figure_11_terrestrial_comparison.png\n")
  } else {
    message("Skipping Figure 11: Landsat NDVI/EVI/LST GeoTIFF stacks not found in data/RS/. Re-export with src/Landsat_VIs_LST_Upo.js to regenerate this figure.")
  }

  # ------------------------------------------------------------------------------
  # Copy pre-generated main (Figs. 8, 9b) and supplemental (Figs. S1–S2, S6–S11) figures
  # ------------------------------------------------------------------------------
  supplemental <- c(
    "Results/phenology_no_fit_cutoff/Figure_08_phenology_metrics.png" = "Figure_08_phenology_metrics.png",
    "Results/phenology_no_fit_cutoff/Figure_09b_spatial_phenology_30m_EVI.png" = "Figure_09b_spatial_phenology_30m_EVI.png",
    "Results/sensitivity_analysis_comparison/06_scale_comparison_overview.png" = "Figure_S1_sensitivity_M1_M7_scale_comparison.png",
    "Results/weather_and_ancillary_analyses/09_lst_vs_airtemp_11h.png" = "Figure_S2_LST_vs_AWS_11h_airtemp.png",
    "Results/weather_and_ancillary_analyses/10_typhoon_khanun_disturbance.png" = "Figure_S6_typhoon_khanun_trajectory.png",
    "Results/phenology_M4_comparison/05_grid_vs_pixel_scatter.png" = "Figure_S7_grid_vs_pixel_phenology_scatter.png",
    "Results/zou_additional_analyses/Fig_A1_zou_wbf_maps.png" = "Figure_S8_zou_wbf_maps.png",
    "Results/zou_open_water_sem/table2_open_water_pixels.png" = "Figure_S8b_table2_open_water_pixels.png",
    "Results/zou_additional_analyses/Fig_A2_sem_covariate_comparison.png" = "Figure_S9_sem_covariate_comparison.png",
    "Results/zou_additional_analyses/Fig_A3_seasonal_gradient_reversal.png" = "Figure_S10_seasonal_gradient_reversal.png",
    "Results/zou_additional_analyses/Fig_A4_typhoon_zou_open_water.png" = "Figure_S11_typhoon_zou_open_water.png"
  )
  for (source in names(supplemental)) {
    target <- file.path(OUT_DIR, supplemental[[source]])
    if (!file.exists(source) || !file.copy(source, target, overwrite = TRUE)) {
      warning("Supplemental figure not copied: ", source)
    }
  }
}

if (mode %in% c("all", "main")) generate_main_figures()
if (mode %in% c("all", "study-map")) generate_study_map()
cat("Figures written to", OUT_DIR, "\n")
