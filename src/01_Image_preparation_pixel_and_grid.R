# Reproducible random streams and locale for this standalone script.
RNGkind("L'Ecuyer-CMRG")
set.seed(42)
invisible(Sys.setlocale("LC_TIME", "C"))

# ==============================================================================
# 01_Image_preparation_pixel_and_grid.R
#
# Purpose:
#   Extract Landsat 8/9 Collection 2 Level-2 (L2SP, 2019–2025) 30 m pixel-level
#   NDVI, EVI, MNDWI, and LST time series for all 640 pixels within the 40 Upo
#   Wetland 120 m grid polygons (40 grids x 16 pixels), classify open surface
#   water per Zou et al. (2017, 2018) (((MNDWI > NDVI) | (MNDWI > EVI)) &
#   (EVI < 0.1)), and aggregate to 120 m grids with open_water_fraction
#   (Manuscript Section 2.3).
#
# Inputs (read-only; never overwritten):
#   - data/input/Upo_wetland_grid.gpkg
#   - data/RS/Landsat_NDVI_Stacked_Upo_2019_2025.tif  (Int16, x10000)
#   - data/RS/Landsat_EVI_Stacked_Upo_2019_2025.tif   (Int16, x10000)
#   - data/RS/Landsat_MNDWI_Stacked_Upo_2019_2025.tif (Int16, x10000)
#   - data/RS/Landsat_LST_Stacked_Upo_2019_2025.tif   (Int16, C x100)
#   - data/input/VI_LST.csv (optional legacy verification check if present)
#
# Outputs:
#   - Results/extracted_data/Upo_wetland_pixels_30m.gpkg : 640 30 m pixel polygons
#   - Results/extracted_data/VI_LST_pixel_30m.csv        : 30 m pixel time series
#   - Results/extracted_data/VI_LST_grid_120m.csv        : 120 m grid aggregated series
# ==============================================================================

suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(dplyr)
  library(tidyr)
  library(lubridate)
})

# ------------------------------------------------------------------------------
# 1. File paths & parameters
# ------------------------------------------------------------------------------
GRID_PATH <- "data/input/Upo_wetland_grid.gpkg"
NDVI_PATH <- "data/RS/Landsat_NDVI_Stacked_Upo_2019_2025.tif"
EVI_PATH  <- "data/RS/Landsat_EVI_Stacked_Upo_2019_2025.tif"
MNDWI_PATH <- "data/RS/Landsat_MNDWI_Stacked_Upo_2019_2025.tif"
LST_PATH  <- "data/RS/Landsat_LST_Stacked_Upo_2019_2025.tif"

REF_GRID_CSV <- "data/input/VI_LST.csv"

OUT_PIXEL_GPKG <- "Results/extracted_data/Upo_wetland_pixels_30m.gpkg"
OUT_PIXEL_CSV  <- "Results/extracted_data/VI_LST_pixel_30m.csv"
OUT_GRID_CSV   <- "Results/extracted_data/VI_LST_grid_120m.csv"
dir.create("Results/extracted_data", recursive = TRUE, showWarnings = FALSE)

stopifnot(
  file.exists(GRID_PATH),
  file.exists(NDVI_PATH),
  file.exists(EVI_PATH),
  file.exists(MNDWI_PATH),
  file.exists(LST_PATH)
)

# ------------------------------------------------------------------------------
# 2. Load 120 m grid and stacked 30 m Landsat rasters
# ------------------------------------------------------------------------------
grid <- st_read(GRID_PATH, quiet = TRUE) |>
  arrange(id)

ndvi <- rast(NDVI_PATH)
evi  <- rast(EVI_PATH)
lst  <- rast(LST_PATH)
mndwi <- rast(MNDWI_PATH)
stopifnot(compareGeom(ndvi, mndwi), identical(names(ndvi), names(mndwi)))

# Verify the remaining optical and thermal stacks
stopifnot(
  identical(names(ndvi), names(evi)),
  identical(names(ndvi), names(lst)),
  compareGeom(ndvi, evi, lst, stopOnError = FALSE)
)

# Reproject grid only if CRS differs
if (!same.crs(ndvi, vect(grid))) {
  grid <- st_transform(grid, crs(ndvi))
}

# Crop stacks to grid bounding box for fast extraction
grid_v <- vect(grid)
ndvi_c <- crop(ndvi, grid_v)
evi_c  <- crop(evi,  grid_v)
lst_c  <- crop(lst,  grid_v)
mndwi_c <- crop(mndwi, grid_v)

# Parse layer metadata from GEE band names: DYYYYMMDD_LANDSAT_{8,9}_P{114,115}_R035
band_names <- names(ndvi_c)
layer_meta <- tibble(
  layer_idx = seq_along(band_names),
  band      = band_names,
  date      = as.Date(substr(band_names, 2, 9), format = "%Y%m%d"),
  year      = as.integer(year(date)),
  DOY       = as.integer(yday(date)),
  satellite = sub("^D[0-9]{8}_(LANDSAT_[0-9]+)_.*$", "\\1", band_names)
)
stopifnot(!anyNA(layer_meta$date), !anyDuplicated(layer_meta$date))

# ------------------------------------------------------------------------------
# 3. Build 30 m pixel lookup & polygon geometry within the 40 grid cells
# ------------------------------------------------------------------------------
px_index <- terra::extract(ndvi_c[[1]], grid_v, cells = TRUE, xy = TRUE) |>
  as_tibble() |>
  transmute(
    grid_id = grid$id[ID],
    cell    = cell,
    x       = x,
    y       = y
  ) |>
  arrange(grid_id, desc(y), x) |>
  group_by(grid_id) |>
  mutate(sub_id = row_number()) |>
  ungroup() |>
  mutate(pixel_id = row_number()) |>
  select(pixel_id, grid_id, sub_id, cell, x, y)

stopifnot(
  nrow(px_index) == nrow(grid) * 16L,
  !anyDuplicated(px_index$cell)
)

# Create 30 m x 30 m polygon geometry for each pixel (for mapping & QGIS)
half_res <- res(ndvi_c) / 2
make_pixel_poly <- function(cx, cy, hx, hy) {
  st_polygon(list(matrix(
    c(cx - hx, cy - hy,
      cx + hx, cy - hy,
      cx + hx, cy + hy,
      cx - hx, cy + hy,
      cx - hx, cy - hy),
    ncol = 2, byrow = TRUE
  )))
}

pixel_polys <- st_sfc(
  mapply(
    make_pixel_poly,
    px_index$x, px_index$y,
    MoreArgs = list(hx = half_res[1], hy = half_res[2]),
    SIMPLIFY = FALSE
  ),
  crs = st_crs(grid)
)

pixels_sf <- st_sf(px_index, geom = pixel_polys)
st_write(pixels_sf, OUT_PIXEL_GPKG, delete_dsn = TRUE, quiet = TRUE)
cat(sprintf("Wrote %d 30 m pixel polygons to %s\n", nrow(pixels_sf), OUT_PIXEL_GPKG))

# ------------------------------------------------------------------------------
# 4. Extract 30 m pixel time series (vectorized across all 640 cells x 446 dates)
# ------------------------------------------------------------------------------
# Extract matrices directly by cropped raster cell index (640 x 446)
ndvi_mat <- as.matrix(ndvi_c[px_index$cell])
evi_mat  <- as.matrix(evi_c[px_index$cell])
lst_mat  <- as.matrix(lst_c[px_index$cell])
mndwi_mat <- as.matrix(mndwi_c[px_index$cell])
mndwi_mat[abs(mndwi_mat) > 10000] <- NA_real_

# Enforce physical [-1, 1] bounds on x10000 integer scale (Section 2.3)
ndvi_mat[ndvi_mat > 10000 | ndvi_mat < -10000] <- NA_real_
evi_mat[evi_mat > 10000   | evi_mat < -10000]  <- NA_real_

# Convert LST from Int16 (deg C * 100) to Kelvin (Kelvin = deg C + 273.15)
kelvin_mat <- lst_mat / 100 + 273.15

n_px   <- nrow(px_index)
n_date <- nrow(layer_meta)

# Build long-format 30 m pixel dataset (ordered by pixel_id, then date)
# Transpose so each pixel's full time series is contiguous in memory
pixel_df <- tibble(
  date      = rep(layer_meta$date, times = n_px),
  kelvin    = as.numeric(t(kelvin_mat)),
  year      = rep(layer_meta$year, times = n_px),
  DOY       = rep(layer_meta$DOY, times = n_px),
  ndvi      = as.numeric(t(ndvi_mat)),
  evi       = as.numeric(t(evi_mat)),
  mndwi     = as.numeric(t(mndwi_mat)),
  pixel_id  = rep(px_index$pixel_id, each = n_date),
  grid_id   = rep(px_index$grid_id, each = n_date),
  sub_id    = rep(px_index$sub_id, each = n_date),
  x         = rep(px_index$x, each = n_date),
  y         = rep(px_index$y, each = n_date),
  satellite = rep(layer_meta$satellite, times = n_px)
)

# Zou et al. (2017, 2018) open-surface water rule: ((MNDWI > NDVI) | (MNDWI > EVI)) & (EVI < 0.1).
# Exported optical indices are integer multiples of 0.0001 (so EVI < 0.1 corresponds to evi < 1000).
# Unknown observations stay missing even if one branch of the OR could be evaluated.
pixel_df <- pixel_df |> mutate(open_water = if_else(
  is.finite(mndwi) & is.finite(evi) & is.finite(ndvi),
  (mndwi > ndvi | mndwi > evi) & evi < 1000, NA))
write.csv(pixel_df, OUT_PIXEL_CSV, row.names = FALSE)
cat(sprintf(
  "Wrote %d rows (%d pixels x %d dates) to %s\n",
  nrow(pixel_df), n_px, n_date, OUT_PIXEL_CSV
))

# ------------------------------------------------------------------------------
# 5. Aggregate 30 m pixels to 120 m grid dataset (mean VI/LST and Zou open-water fraction)
# ------------------------------------------------------------------------------
grid_df <- pixel_df |>
  group_by(grid_id, date, year, DOY) |>
  summarise(
    n_ndvi = sum(!is.na(ndvi)),
    n_evi  = sum(!is.na(evi)),
    n_lst  = sum(!is.na(kelvin)),
    n_classified = sum(!is.na(open_water)),
    n_open_water = sum(open_water, na.rm = TRUE),
    open_water_fraction = if_else(n_classified == 16L, n_open_water / 16, NA_real_),
    kelvin = if_else(n_lst  > 0L, mean(kelvin, na.rm = TRUE), NA_real_),
    ndvi   = if_else(n_ndvi > 0L, mean(ndvi,   na.rm = TRUE), NA_real_),
    evi    = if_else(n_evi  > 0L, mean(evi,    na.rm = TRUE), NA_real_),
    .groups = "drop"
  ) |>
  rename(id = grid_id) |>
  select(date, kelvin, year, DOY, ndvi, evi, id, n_ndvi, n_evi, n_lst,
         n_classified, n_open_water, open_water_fraction) |>
  arrange(id, date)

write.csv(grid_df, OUT_GRID_CSV, row.names = FALSE)
cat(sprintf(
  "Wrote %d rows (%d grids x %d dates) to %s\n",
  nrow(grid_df), length(unique(grid_df$id)), n_date, OUT_GRID_CSV
))

# ------------------------------------------------------------------------------
# 6. Optional equivalence check against legacy VI_LST.csv (if present)
# ------------------------------------------------------------------------------
if (file.exists(REF_GRID_CSV)) {
  ref_df <- read.csv(REF_GRID_CSV, stringsAsFactors = FALSE) |>
    mutate(date = as.Date(date)) |>
    arrange(id, date)

  stopifnot(
    nrow(grid_df) == nrow(ref_df),
    identical(grid_df$id, ref_df$id),
    identical(grid_df$date, ref_df$date),
    identical(grid_df$n_ndvi, ref_df$n_ndvi),
    identical(grid_df$n_evi,  ref_df$n_evi),
    identical(grid_df$n_lst,  ref_df$n_lst),
    identical(is.na(grid_df$ndvi),   is.na(ref_df$ndvi)),
    identical(is.na(grid_df$evi),    is.na(ref_df$evi)),
    identical(is.na(grid_df$kelvin), is.na(ref_df$kelvin))
  )

  max_diff_ndvi   <- max(abs(grid_df$ndvi   - ref_df$ndvi),   na.rm = TRUE)
  max_diff_evi    <- max(abs(grid_df$evi    - ref_df$evi),    na.rm = TRUE)
  max_diff_kelvin <- max(abs(grid_df$kelvin - ref_df$kelvin), na.rm = TRUE)

  cat(sprintf(
    "Verification vs %s PASSED (max abs diff: ndvi=%.2e, evi=%.2e, kelvin=%.2e)\n",
    REF_GRID_CSV, max_diff_ndvi, max_diff_evi, max_diff_kelvin
  ))
}

# ------------------------------------------------------------------------------
# 7. Quick summary of 2022-2024 pixel-level usable observations for phenology
# ------------------------------------------------------------------------------
cat("\n--- 2022-2024 30 m pixel observation summary (DOY 60-335, finite NDVI) ---\n")
px_summary <- pixel_df |>
  filter(year %in% 2022:2024, between(DOY, 60L, 335L)) |>
  group_by(year, pixel_id) |>
  summarise(
    n_valid_ndvi = sum(!is.na(ndvi)),
    n_gt_m02     = sum(!is.na(ndvi) & ndvi > -2000),
    .groups = "drop"
  ) |>
  group_by(year) |>
  summarise(
    pixels         = n(),
    min_valid_ndvi = min(n_valid_ndvi),
    med_valid_ndvi = median(n_valid_ndvi),
    max_valid_ndvi = max(n_valid_ndvi),
    min_gt_m02     = min(n_gt_m02),
    med_gt_m02     = median(n_gt_m02),
    max_gt_m02     = max(n_gt_m02),
    .groups = "drop"
  )
print(px_summary)
