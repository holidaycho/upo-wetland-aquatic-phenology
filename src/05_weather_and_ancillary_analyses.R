# Reproducible random streams and locale for this standalone script.
RNGkind("L'Ecuyer-CMRG")
set.seed(42)
invisible(Sys.setlocale("LC_TIME", "C"))

# ==============================================================================
# 05_weather_and_ancillary_analyses.R
#
# Purpose:
#   Compute meteorological, hydrological, thermal, and disturbance ancillary
#   analyses (Manuscript Sections 2.1–2.5, 3.1–3.3; Table 1; Figures 2, 3, 11,
#   S2, S6):
#     1. Updated Table 1 image counts & monthly temporal distribution
#     2. Thermal ranking of all 40 grids — verifying Grid 24 & Grid 34
#     3. Hourly AWS air temp (OBS_AWS_919_2022_2024.csv; 11:00 KST Landsat
#        overpass hour, daily mean, daily max) + daily precipitation/wind
#        (SURFACE_AWS_919_DAY_2022_2024.csv, CP949) vs. Landsat LST, including
#        2024-07-30, 2024-08-07, and the 2022-08-25 -> 2022-08-26 24-hour jump
#     4. First-order harmonic temperature model for all 40 grids x 3 yrs
#        and Changnyeong AWS air temperature
#     5. Typhoon Khanun (Aug 9–10, 2023) quantitative deviation from the
#        expected M4 phenological trajectory + rainfall & water-level surge
#     6. Terrestrial vegetation phenology (Willow & Common Reed, Fig. 11) on
#        the unified Landsat C2 L2SP dataset
#
# Encoding note:
#   The unused Korean station-name field is skipped to avoid locale conversion;
#   daily weather fields are read using CP949.
#
# Outputs (Results/weather_and_ancillary_analyses/):
#   - 01_table1_image_counts_by_year.csv
#   - 02_image_counts_by_month.csv
#   - 03_grid_thermal_ranks.csv
#   - 04_lst_vs_hourly_aws_airtemp.csv
#   - 05_weather_annual_summary.csv
#   - 06_harmonic_temperature_models.csv
#   - 07_typhoon_khanun_trajectory_deviation.csv
#   - 08_terrestrial_willow_reed_phenology.csv
#   - 09_lst_vs_airtemp_11h.png
#   - 10_typhoon_khanun_disturbance.png
#   - sessionInfo.txt
# ==============================================================================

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

OUT_DIR <- "Results/weather_and_ancillary_analyses"
YEARS   <- 2022:2024
PN      <- c("mn", "mx", "sos", "rsp", "eos", "rau")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# 1. Load 120 m grid dataset & compute Table 1 image counts (Manuscript Section 3.2)
# ------------------------------------------------------------------------------
grid_csv_path <- if (file.exists("Results/extracted_data/VI_LST_grid_120m.csv")) {
  "Results/extracted_data/VI_LST_grid_120m.csv"
} else {
  "data/input/VI_LST_grid_120m.csv"
}
df_grid <- read.csv(grid_csv_path, stringsAsFactors = FALSE) |>
  mutate(
    date  = as.Date(date),
    year  = as.integer(year(date)),
    month = as.integer(month(date)),
    DOY   = as.integer(yday(date)),
    NDVI  = if_else(n_ndvi == 16L, ndvi / 10000, NA_real_),
    EVI   = if_else(n_evi  == 16L, evi  / 10000, NA_real_),
    LST_C = if_else(n_lst  == 16L, kelvin - 273.15, NA_real_)
  ) |>
  filter(year %in% YEARS)

date_cov <- df_grid |>
  group_by(year, month, date, DOY) |>
  summarise(
    n_grids_any_ndvi = sum(n_ndvi > 0L),
    n_grids_full16_ndvi = sum(n_ndvi == 16L),
    n_grids_full16_evi  = sum(n_evi  == 16L),
    n_grids_full16_lst  = sum(n_lst  == 16L),
    n_grids_full16_all  = sum(n_ndvi == 16L & n_evi == 16L & n_lst == 16L),
    .groups = "drop"
  )

table1_year <- date_cov |>
  group_by(year) |>
  summarise(
    total_L2SP_scenes         = n(),
    scenes_any_full16_ndvi    = sum(n_grids_full16_ndvi > 0L),
    scenes_any_full16_evi     = sum(n_grids_full16_evi  > 0L),
    scenes_any_full16_lst     = sum(n_grids_full16_lst  > 0L),
    scenes_all40_full16_vi_lst = sum(n_grids_full16_all == 40L),
    scenes_jul_aug_all40      = sum(month %in% 7L:8L & n_grids_full16_all == 40L),
    .groups = "drop"
  )

table1_month <- date_cov |>
  group_by(year, month) |>
  summarise(
    total_scenes           = n(),
    scenes_any_full16_ndvi = sum(n_grids_full16_ndvi > 0L),
    scenes_all40_full16    = sum(n_grids_full16_all == 40L),
    .groups = "drop"
  )

write.csv(table1_year,  file.path(OUT_DIR, "01_table1_image_counts_by_year.csv"), row.names = FALSE)
write.csv(table1_month, file.path(OUT_DIR, "02_image_counts_by_month.csv"),       row.names = FALSE)
cat("=== 1. UPDATED TABLE 1 IMAGE COUNTS (Landsat 8/9 C2 L2SP, 2022-2024) ===\n")
print(table1_year, width = Inf)

# ------------------------------------------------------------------------------
# 2. Thermal ranking of all 40 grids on BALANCED complete LST dates (Section 2.1)
#    (Uses common complete 40-grid dates to avoid missing-date bias)
# ------------------------------------------------------------------------------
complete_lst_dates <- df_grid |>
  filter(is.finite(LST_C)) |>
  group_by(date) |>
  summarise(n_ok = n(), .groups = "drop") |>
  filter(n_ok == 40L) |>
  pull(date)

grid_ranks_all <- df_grid |>
  filter(date %in% complete_lst_dates) |>
  group_by(id) |>
  summarise(
    n_all_complete = n(),
    mean_LST_all_C = mean(LST_C),
    n_jja_complete = sum(month %in% 6L:8L),
    mean_LST_JJA_C = mean(LST_C[month %in% 6L:8L]),
    mean_LST_gs_C  = mean(LST_C[between(DOY, 92L, 304L)]),
    mean_NDVI_gs   = mean(NDVI[between(DOY, 92L, 304L)], na.rm = TRUE),
    .groups = "drop"
  ) |>
  arrange(desc(mean_LST_gs_C)) |>
  mutate(
    rank_warmest_gs  = row_number(),
    rank_coldest_gs  = n() - row_number() + 1L,
    rank_warmest_JJA = rank(-mean_LST_JJA_C, ties.method = "min"),
    rank_coldest_JJA = rank(mean_LST_JJA_C,  ties.method = "min"),
    eastern          = id %in% c(28L, 34L, 39L, 43L, 47L, 48L)
  )

write.csv(grid_ranks_all, file.path(OUT_DIR, "03_grid_thermal_ranks.csv"), row.names = FALSE)
cat(sprintf("\n=== 2. BALANCED GRID THERMAL RANKS (Warmest 3, Grid 24, Coldest 3; n = %d complete LST dates) ===\n", length(complete_lst_dates)))
grid_ranks_all |>
  filter(rank_warmest_gs <= 3L | id %in% c(24L, 34L) | rank_coldest_gs <= 3L) |>
  distinct() |>
  arrange(rank_warmest_gs) |>
  print(width = Inf)

# ------------------------------------------------------------------------------
# 3. Hourly AWS Air Temp (OBS_AWS_919_2022_2024.csv) & Daily Precip/Wind vs. LST
# ------------------------------------------------------------------------------
hourly_files <- "data/input/OBS_AWS_919_2022_2024.csv"

aws_hourly <- map_dfr(hourly_files, function(f) {
  raw <- read.csv(f, colClasses = c("integer", "NULL", "character", "numeric"), stringsAsFactors = FALSE, check.names = FALSE)
  tibble(
    station  = as.integer(raw$AWSID),
    datetime = as.POSIXct(raw$date_time, format = "%m/%d/%Y %H:%M", tz = "Asia/Seoul"),
    temp_C   = as.numeric(raw$temp)
  )
}) |>
  mutate(
    date  = as.Date(datetime, tz = "Asia/Seoul"),
    year  = as.integer(year(date)),
    month = as.integer(month(date)),
    DOY   = as.integer(yday(date)),
    hour  = as.integer(hour(datetime))
  )

# Daily aggregates from hourly OBS_AWS_919 + exact Landsat overpass hour (~11:00 KST)
aws_daily_from_hr <- aws_hourly |>
  group_by(date, year, month, DOY) |>
  summarise(
    n_hours      = sum(is.finite(temp_C)),
    Tair_mean_C  = mean(temp_C, na.rm = TRUE),
    Tair_min_C   = min(temp_C,  na.rm = TRUE),
    Tair_max_C   = max(temp_C,  na.rm = TRUE),
    Tair_10h_C   = { v <- temp_C[hour == 10L]; if (length(v)) mean(v, na.rm = TRUE) else NA_real_ },
    Tair_11h_C   = { v <- temp_C[hour == 11L]; if (length(v)) mean(v, na.rm = TRUE) else NA_real_ },
    Tair_12h_C   = { v <- temp_C[hour == 12L]; if (length(v)) mean(v, na.rm = TRUE) else NA_real_ },
    .groups = "drop"
  )

# Daily precipitation & wind from SURFACE_AWS_919_DAY_*.csv (CP949)
daily_files <- "data/input/SURFACE_AWS_919_DAY_2022_2024.csv"
aws_daily_precip <- map_dfr(daily_files, function(f) {
  raw <- read.csv(f, fileEncoding = "CP949", stringsAsFactors = FALSE, check.names = FALSE)
  tibble(
    date      = as.Date(raw$date, format = "%m/%d/%Y"),
    precip_mm = as.numeric(raw$precp),
    wind_ms   = as.numeric(raw$mean_wind_speed)
  )
})

aws_daily <- aws_daily_from_hr |>
  left_join(aws_daily_precip, by = "date")

# Annual & summer weather summary (plus monthly max check)
weather_annual <- aws_daily |>
  group_by(year) |>
  summarise(
    n_days              = n(),
    annual_Tair_mean_C  = mean(Tair_mean_C, na.rm = TRUE),
    annual_Tair_11h_C   = mean(Tair_11h_C,  na.rm = TRUE),
    jul_aug_Tair_mean_C = mean(Tair_mean_C[month %in% 7L:8L], na.rm = TRUE),
    jul_aug_Tair_11h_C  = mean(Tair_11h_C[month %in% 7L:8L],  na.rm = TRUE),
    annual_precip_mm    = sum(precip_mm, na.rm = TRUE),
    jul_aug_precip_mm   = sum(precip_mm[month %in% 7L:8L], na.rm = TRUE),
    max_daily_precip_mm = max(precip_mm, na.rm = TRUE),
    .groups = "drop"
  )
write.csv(weather_annual, file.path(OUT_DIR, "05_weather_annual_summary.csv"), row.names = FALSE)
cat("\n=== 3a. ANNUAL WEATHER SUMMARY (OBS_AWS_919 + Daily Precip) ===\n")
print(weather_annual, width = Inf)

# Match Landsat complete dates (+ 2024-07-30, n=39) with hourly AWS 11:00 KST air temp
lst_date_summary <- df_grid |>
  filter(is.finite(LST_C)) |>
  group_by(date, year, month, DOY) |>
  summarise(
    n_grids      = n(),
    LST_mean_C   = mean(LST_C),
    LST_min_C    = min(LST_C),
    LST_max_C    = max(LST_C),
    NDVI_mean    = mean(NDVI, na.rm = TRUE),
    .groups = "drop"
  ) |>
  filter(n_grids == 40L | date == as.Date("2024-07-30")) |>
  left_join(aws_daily, by = c("date", "year", "month", "DOY")) |>
  mutate(
    diff_LST_minus_T11h  = LST_mean_C - Tair_11h_C,
    diff_LST_minus_Tmean = LST_mean_C - Tair_mean_C,
    diff_LST_minus_Tmax  = LST_mean_C - Tair_max_C,
    season = case_when(
      month %in% c(12L, 1L, 2L) ~ "Winter (DJF)",
      month %in% 3L:5L          ~ "Spring (MAM)",
      month %in% 6L:8L          ~ "Summer (JJA)",
      TRUE                      ~ "Autumn (SON)"
    )
  )

write.csv(lst_date_summary, file.path(OUT_DIR, "04_lst_vs_hourly_aws_airtemp.csv"), row.names = FALSE)

cat("\n=== 3b. LANDSAT LST vs HOURLY AWS AIR TEMP (11:00 KST) BY SEASON ===\n")
lst_date_summary |>
  group_by(season) |>
  summarise(
    n_dates            = n(),
    med_LST_C          = median(LST_mean_C),
    med_T11h_C         = median(Tair_11h_C, na.rm = TRUE),
    med_diff_11h       = median(diff_LST_minus_T11h, na.rm = TRUE),
    med_diff_dailymean = median(diff_LST_minus_Tmean, na.rm = TRUE),
    max_LST_C          = max(LST_mean_C),
    .groups = "drop"
  ) |> print(width = Inf)

cat("\n=== 3c. PEAK-SUMMER & 24-HOUR JUMP DATES (Section 3.1) ===\n")
lst_date_summary |>
  filter(date %in% as.Date(c("2022-08-25", "2022-08-26", "2024-07-30", "2024-08-06", "2024-08-07", "2024-08-14"))) |>
  select(date, n_grids, LST_mean_C, LST_max_C, Tair_11h_C, Tair_mean_C, Tair_max_C,
         diff_LST_minus_T11h, diff_LST_minus_Tmean, precip_mm, wind_ms, NDVI_mean) |>
  print(width = Inf)

# Plot: Landsat LST vs 11:00 KST AWS Air Temperature (104 matched LST dates; 103 with finite 11:00 KST reading, 2022-12-31 NA)
p_air <- ggplot(lst_date_summary, aes(Tair_11h_C, LST_mean_C, color = NDVI_mean)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey40") +
  geom_point(size = 2.5, alpha = 0.9) +
  scale_color_viridis_c(name = "Mean NDVI") +
  theme_bw() +
  labs(
    title = "Landsat Radiometric Surface Temperature (LST) vs. Overpass-Hour (11:00 KST) Air Temperature",
    subtitle = "Changnyeong AWS Station 919 (2022–2024; n = 103 dates with 11:00 KST readings)",
    x = "AWS 11:00 KST air temperature (°C)",
    y = "Mean Landsat LST across 40 wetland grids (°C)"
  )
ggsave(file.path(OUT_DIR, "09_lst_vs_airtemp_11h.png"), p_air, width = 8.5, height = 6, dpi = 300, bg = "white")

# ------------------------------------------------------------------------------
# 4. Harmonic Temperature Model (Section 2.4: T(t) = a0 + a1 sin + b1 cos)
# ------------------------------------------------------------------------------
fit_harmonic_simple <- function(doy, temp) {
  ok <- is.finite(doy) & is.finite(temp)
  doy <- doy[ok]; temp <- temp[ok]
  m <- lm(temp ~ sin(2 * pi * doy / 365) + cos(2 * pi * doy / 365))
  cf <- coef(m)
  s  <- summary(m)
  t_seq <- seq(1, 365, by = 0.05)
  pred  <- cf[1] + cf[2] * sin(2 * pi * t_seq / 365) + cf[3] * cos(2 * pi * t_seq / 365)
  d2    <- -(2 * pi / 365)^2 * (cf[2] * sin(2 * pi * t_seq / 365) + cf[3] * cos(2 * pi * t_seq / 365))
  sos_t <- t_seq[which(d2 < 0)[1]]
  eos_t <- t_seq[which(d2 > 0 & t_seq > sos_t)[1]]
  tibble(
    n         = length(doy),
    a0        = unname(cf[1]),
    a1        = unname(cf[2]),
    b1        = unname(cf[3]),
    amplitude = sqrt(cf[2]^2 + cf[3]^2),
    peak_DOY  = t_seq[which.max(pred)],
    peak_T_C  = max(pred),
    min_T_C   = min(pred),
    SOS_inflect_DOY = sos_t,
    EOS_inflect_DOY = eos_t,
    R2        = s$r.squared,
    adj_R2    = s$adj.r.squared,
    RMSE_C    = sqrt(mean(resid(m)^2))
  )
}

harm_lst <- expand_grid(id = sort(unique(df_grid$id)), year = YEARS) |>
  pmap_dfr(function(id, year) {
    sub <- df_grid |> filter(.data$id == .env$id, .data$year == .env$year, is.finite(LST_C))
    fit_harmonic_simple(sub$DOY, sub$LST_C) |>
      mutate(series = "Landsat_LST", id = as.character(id), year = year, .before = 1L)
  })

harm_air <- map_dfr(YEARS, function(yr) {
  sub <- aws_daily |> filter(year == yr)
  bind_rows(
    fit_harmonic_simple(sub$DOY, sub$Tair_mean_C) |> mutate(series = "AWS_Tair_daily_mean", id = "AWS_919", year = yr, .before = 1L),
    fit_harmonic_simple(sub$DOY, sub$Tair_11h_C)  |> mutate(series = "AWS_Tair_11h_KST",    id = "AWS_919", year = yr, .before = 1L)
  )
})

harm_all <- bind_rows(harm_lst, harm_air)
write.csv(harm_all, file.path(OUT_DIR, "06_harmonic_temperature_models.csv"), row.names = FALSE)

cat("\n=== 4. HARMONIC TEMPERATURE MODEL SUMMARY (Section 2.4 & 3.1) ===\n")
harm_all |>
  group_by(series, year) |>
  summarise(
    n_models  = n(),
    med_a0    = median(a0),
    med_amp   = median(amplitude),
    med_peakT = median(peak_T_C),
    med_peakD = median(peak_DOY),
    med_R2    = median(R2),
    med_RMSE  = median(RMSE_C),
    .groups = "drop"
  ) |> print(width = Inf)

# ------------------------------------------------------------------------------
# 5. Typhoon Khanun (Aug 9–10, 2023) Quantitative Trajectory Deviation (Section 3.2)
# ------------------------------------------------------------------------------
# Read the named fields in the current water-level input.
wl_raw <- read.csv("data/input/river_water_level.csv", stringsAsFactors = FALSE, check.names = FALSE)
wl <- tibble(
  date          = as.Date(wl_raw$date, format = "%m/%d/%Y"),
  year          = as.integer(wl_raw$year),
  month         = as.integer(wl_raw$month),
  wl_mean_m     = as.numeric(wl_raw$mean_water_level),
  wl_min_m      = as.numeric(wl_raw$min_water_level),
  wl_max_m      = as.numeric(wl_raw$max_water_level)
)

obs120 <- read.csv("Results/phenology_M4_120m/obs_M4.csv", stringsAsFactors = FALSE) |>
  mutate(date = as.Date(date))
obs30  <- read.csv("Results/phenology_M4_30m/obs_M4.csv", stringsAsFactors = FALSE) |>
  mutate(date = as.Date(date))

# Summarize 2023 Jul-Oct residuals (observed - expected M4 curve) at 120 m & 30 m
typh_120 <- obs120 |>
  filter(year == 2023L, between(DOY, 180L, 305L)) |>
  group_by(VI, date, DOY) |>
  summarise(
    scale        = "120m_grid",
    n_units      = n(),
    med_observed = median(observed),
    med_fitted   = median(fitted),
    med_residual = median(residual),
    mean_resid   = mean(residual),
    q25_resid    = quantile(residual, 0.25),
    q75_resid    = quantile(residual, 0.75),
    pct_neg_gt01 = 100 * mean(residual < -0.10),
    .groups = "drop"
  )

typh_30 <- obs30 |>
  filter(year == 2023L, between(DOY, 180L, 305L)) |>
  group_by(VI, date, DOY) |>
  summarise(
    scale        = "30m_pixel",
    n_units      = n(),
    med_observed = median(observed),
    med_fitted   = median(fitted),
    med_residual = median(residual),
    mean_resid   = mean(residual),
    q25_resid    = quantile(residual, 0.25),
    q75_resid    = quantile(residual, 0.75),
    pct_neg_gt01 = 100 * mean(residual < -0.10),
    .groups = "drop"
  )

typh_all <- bind_rows(typh_120, typh_30) |>
  left_join(wl |> select(date, wl_mean_m, wl_max_m), by = "date") |>
  left_join(aws_daily |> select(date, precip_mm, Tair_mean_C), by = "date") |>
  arrange(scale, VI, date)

write.csv(typh_all, file.path(OUT_DIR, "07_typhoon_khanun_trajectory_deviation.csv"), row.names = FALSE)

cat("\n=== 5a. TYPHOON KHANUN HYDROLOGICAL SURGE (Aug 5-15, 2023) ===\n")
wl |>
  filter(between(date, as.Date("2023-08-05"), as.Date("2023-08-15"))) |>
  left_join(aws_daily |> select(date, precip_mm), by = "date") |>
  arrange(date) |>
  select(date, wl_mean_m, wl_max_m, precip_mm) |>
  print(n = 15, width = Inf)

cat("\n=== 5b. 2023 JUL-OCT PHENOLOGICAL TRAJECTORY DEVIATION (120 m, M4) ===\n")
typh_all |>
  filter(scale == "120m_grid") |>
  select(VI, date, DOY, n_units, med_observed, med_fitted, med_residual, q25_resid, q75_resid, pct_neg_gt01, wl_mean_m) |>
  print(n = 30, width = Inf)

# Plot Typhoon Khanun residual trajectory & water level (Jul-Oct 2023)
wl_2023 <- wl |> filter(year == 2023L, between(yday(date), 180L, 305L)) |> mutate(DOY = yday(date))
p_typh <- ggplot(filter(typh_all, scale == "120m_grid", n_units >= 30L), aes(DOY, med_residual, color = VI)) +
  geom_vline(xintercept = c(221, 222), linetype = 2, color = "firebrick", linewidth = 0.7) +
  geom_hline(yintercept = 0, linetype = 3, color = "grey40") +
  geom_ribbon(aes(ymin = q25_resid, ymax = q75_resid, fill = VI), alpha = 0.18, color = NA) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2.4) +
  annotate("text", x = 223, y = 0.12, label = "Typhoon Khanun\n(Aug 9–10, DOY 221–222)", hjust = 0, size = 3.2, color = "firebrick") +
  theme_bw() +
  labs(
    title = "2023 Vegetation Index Deviation from Fitted M4 Phenological Trajectory Around Typhoon Khanun",
    subtitle = "Median (± IQR) of observed minus fitted VI across 120 m grids (dates with n >= 30 grids)",
    x = "Day of year (2023)", y = "Observed minus expected VI (residual)"
  )
ggsave(file.path(OUT_DIR, "10_typhoon_khanun_disturbance.png"), p_typh, width = 9.5, height = 5.2, dpi = 300, bg = "white")

# ------------------------------------------------------------------------------
# 6. Terrestrial Vegetation Phenology (Willow & Common Reed, Fig. 11, C2 L2SP)
# ------------------------------------------------------------------------------
rs_paths <- c(
  "data/RS/Landsat_NDVI_Stacked_Upo_2019_2025.tif",
  "data/RS/Landsat_EVI_Stacked_Upo_2019_2025.tif",
  "data/RS/Landsat_LST_Stacked_Upo_2019_2025.tif"
)
if (all(file.exists(rs_paths))) {
  wr_pts <- st_read("data/input/WillowReed_squares_120m.gpkg", quiet = TRUE)
  ndvi_r <- rast(rs_paths[1])
  evi_r  <- rast(rs_paths[2])
  lst_r  <- rast(rs_paths[3])

  bnames <- names(ndvi_r)
  dates_r <- as.Date(substr(bnames, 2, 9), format = "%Y%m%d")
  yr_r    <- as.integer(year(dates_r))
  keep_l  <- which(yr_r %in% YEARS)

  ex_n <- terra::extract(ndvi_r[[keep_l]], vect(wr_pts), fun = mean, na.rm = TRUE)[, -1, drop = FALSE]
  ex_e <- terra::extract(evi_r[[keep_l]],  vect(wr_pts), fun = mean, na.rm = TRUE)[, -1, drop = FALSE]
  ex_l <- terra::extract(lst_r[[keep_l]],  vect(wr_pts), fun = mean, na.rm = TRUE)[, -1, drop = FALSE]

  wr_df <- map_dfr(seq_len(nrow(wr_pts)), function(i) {
    tibble(
      id    = wr_pts$id[i],
      Veg   = wr_pts$Veg[i],
      date  = dates_r[keep_l],
      year  = yr_r[keep_l],
      DOY   = as.integer(yday(dates_r[keep_l])),
      NDVI  = as.numeric(ex_n[i, ]) / 10000,
      EVI   = as.numeric(ex_e[i, ]) / 10000,
      LST_C = as.numeric(ex_l[i, ]) / 100
    )
  })

  get_phen_20 <- function(t, y) {
    p <- which.max(y); peak <- t[p]; amp <- diff(range(y))
    th <- min(y) + 0.2 * amp
    i <- seq_len(length(y) - 1L)
    up <- which(head(y, -1L) < th & tail(y, -1L) >= th & i < p)
    dn <- which(head(y, -1L) >= th & tail(y, -1L) < th & i >= p)
    cross <- function(j) t[j] + (th - y[j]) * (t[j + 1L] - t[j]) / (y[j + 1L] - y[j])
    sos <- if (length(up)) cross(tail(up, 1L)) else NA_real_
    eos <- if (length(dn)) cross(dn[1L]) else NA_real_
    tibble(SOS20 = sos, EOS20 = eos, LGS20 = eos - sos, peak_DOY = peak, peak_VI = max(y))
  }

  wr_phen <- expand_grid(id = wr_pts$id, year = YEARS, VI = c("EVI", "NDVI")) |>
    pmap_dfr(function(id, year, VI) {
      sub <- wr_df |> filter(.data$id == .env$id, .data$year == .env$year, is.finite(NDVI), is.finite(.data[[VI]])) |> arrange(DOY)
      veg_nm <- unique(sub$Veg)[1]
      t <- sub$DOY; y <- sub[[VI]]; n <- length(y)
      tout <- seq(1, if (leap_year(year)) 366 else 365, by = 0.1)
      fit <- FitDL.Beck(y = y, t = t, tout = tout, w = rep(1, n), method = "nlminb", iters = 1L)
      cf  <- fit$par["nlminb", PN]
      yhat <- doubleLog.Beck(cf, t); fitted <- doubleLog.Beck(cf, tout)
      resid <- y - yhat
      bind_cols(
        tibble(id = id, Veg = veg_nm, year = year, VI = VI, n = n,
               R2 = 1 - sum(resid^2) / sum((y - mean(y))^2),
               RMSE = sqrt(mean(resid^2))),
        get_phen_20(tout, fitted)
      )
    })

  write.csv(wr_phen, file.path(OUT_DIR, "08_terrestrial_willow_reed_phenology.csv"), row.names = FALSE)
  cat("\n=== 6. TERRESTRIAL VEGETATION PHENOLOGY (Willow & Common Reeds, C2 L2SP) ===\n")
  print(wr_phen, n = 20, width = Inf)
} else {
  message("Skipping Section 6 (terrestrial willow/reed phenology): Landsat GeoTIFF stacks not found in data/RS/. Re-export with src/Landsat_VIs_LST_Upo.js to regenerate 08_terrestrial_willow_reed_phenology.csv.")
}

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("\nAll remaining analyses saved to:", normalizePath(OUT_DIR), "\n")
