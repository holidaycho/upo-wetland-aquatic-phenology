# Reproducible random streams for this standalone script.
RNGkind("L'Ecuyer-CMRG")
set.seed(42)
invisible(Sys.setlocale("LC_TIME", "C"))

# ==============================================================================
# 09_zou_additional_analyses.R
#
# Purpose:
#   Follow-up diagnostics and non-circular sensitivity analyses evaluating the
#   Zou et al. (2017, 2018) open-surface water method and spatial/seasonal
#   structure at Upo Wetland (Manuscript Sections 2.4–2.5, 3.2–3.4; Tables 3–4;
#   Figures S8–S11):
#     A. Multi-year & seasonal Zou Water Body Frequency (WBF) (2019–2025,
#        2019–2021 pre-study, 2022–2024 study; annual vs. summer JJA) and
#        threshold behavior (>= 0.75 vs. JJA thresholds).
#     B. Non-circular SEM covariate comparison across Table 2 (6 dates) and all
#        16 July–August dates:
#          (1) Baseline SEM: VI ~ LST
#          (2) Same-date Zou OWF: VI ~ LST + OWF_zou_date
#          (3) Pre-study 2019–2021 Zou JJA WBF (temporally independent)
#          (4) Same-date MNDWI > 0 fraction (spectrally independent of NIR/Red/Blue)
#          (5) Same-date continuous grid-mean MNDWI (spectrally independent + sub-pixel)
#     C. Year-round & winter gradient-reversal diagnostic (all 102 complete
#        dates), including distance to main water-body shoreline (Upo_water.gpkg)
#        for testing 100 m TIRS land-adjacency leakage vs. depth/inflow/MNDWI.
#     D. Phenology & Typhoon Khanun diagnostics:
#          (D1) Per-grid M4 observation exclusion rates (Section 3.3)
#          (D2) Zou-stratified 30 m phenology LMMs (pre-study 2019–2021,
#               2022–2024 study, same-year JJA WBF < 0.50, and legacy R^2 >= 0.70)
#          (D3) Typhoon Khanun 2023 Zou open-water area dynamics (Section 3.2)
#          (D4) Spatial-residual Moran's I check and paired within-grid queen
#               ML SEMs for 120 m phenology contrasts (Section 3.3, Table 3)
#     E. Summary diagnostic figures (PNG, 300 dpi).
#
# Inputs (read-only; prefers Results/extracted_data/ from script 01, falling back to data/input/ for VI_LST CSVs):
#   - VI_LST_pixel_30m.csv
#   - VI_LST_grid_120m.csv
#   - Results/spatial_vi_aggregation/grid_vi_distributions.csv
#   - Results/spatial_vi_aggregation/mean_median_spatial_models.csv
#   - Results/phenology_M4_120m/pheno_M4.csv
#   - Results/phenology_M4_30m/pheno_M4.csv
#   - Results/weather_and_ancillary_analyses/07_typhoon_khanun_trajectory_deviation.csv
#   - data/input/Upo_wetland_grid.gpkg
#   - data/input/Upo_water.gpkg
#   - data/input/river_water_level.csv
#
# Outputs (Results/zou_additional_analyses/):
#   - 01_grid_zou_wbf_summary.csv
#   - 02_sector_zou_wbf_thresholds.csv
#   - 03_sem_covariate_comparison_16dates.csv
#   - 04_sem_covariate_comparison_table2.csv
#   - 05_sem_covariate_summary_counts.csv
#   - 06_yearround_gradient_and_shoreline_102dates.csv
#   - 07_seasonal_gradient_summary.csv
#   - 08_winter_sem_diagnostics.csv
#   - 09_m4_per_grid_exclusion_rates.csv
#   - 10_phenology_30m_zou_stratified_lmm.csv
#   - 11_typhoon_khanun_zou_open_water.csv
#   - 12_phenology_lmm_spatial_check.csv
#   - Fig_A1_zou_wbf_maps.png
#   - Fig_A2_sem_covariate_comparison.png
#   - Fig_A3_seasonal_gradient_reversal.png
#   - Fig_A4_typhoon_zou_open_water.png
#   - sessionInfo.txt
# ==============================================================================

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(lubridate)
  library(nlme)
  library(ggplot2)
})

OUT_DIR <- "Results/zou_additional_analyses"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

EAST_IDS <- c(28L, 34L, 39L, 43L, 47L, 48L)
TABLE2_DATES <- c("2022-07-25", "2022-08-25", "2023-07-27",
                  "2023-08-12", "2024-07-30", "2024-08-14")

# Reuse exact Moran & ML SEM functions from 04_spatial_vi_aggregation.R
source_text <- readLines("src/04_spatial_vi_aggregation.R", encoding = "UTF-8", warn = FALSE)
end_idx <- grep("# --- Main analysis (run from project root) ---", source_text, fixed = TRUE)
stopifnot(length(end_idx) == 1L)
eval(parse(text = source_text[seq_len(end_idx - 1L)]))

# ------------------------------------------------------------------------------
# 0. Load datasets & build spatial weights + shoreline distance
# ------------------------------------------------------------------------------
resolve_extracted <- function(name) {
  p <- file.path("Results/extracted_data", name)
  if (file.exists(p)) p else file.path("data/input", name)
}
px <- read.csv(resolve_extracted("VI_LST_pixel_30m.csv"), stringsAsFactors = FALSE) |>
  mutate(date = as.Date(date), month = as.integer(month(date)))
gr <- read.csv(resolve_extracted("VI_LST_grid_120m.csv"), stringsAsFactors = FALSE) |>
  mutate(date = as.Date(date), month = as.integer(month(date)))
vi_dist <- read.csv("Results/spatial_vi_aggregation/grid_vi_distributions.csv", stringsAsFactors = FALSE)
ref_mod <- read.csv("Results/spatial_vi_aggregation/mean_median_spatial_models.csv", stringsAsFactors = FALSE)

grid_sf  <- st_read("data/input/Upo_wetland_grid.gpkg", quiet = TRUE) |> arrange(id)
water_sf <- st_read("data/input/Upo_water.gpkg", quiet = TRUE)
if (st_crs(water_sf) != st_crs(grid_sf)) water_sf <- st_transform(water_sf, st_crs(grid_sf))

# Distance from each 120 m grid centroid to nearest shoreline (boundary of Upo_water)
water_boundary <- st_boundary(st_union(water_sf))
grid_cent <- st_centroid(st_geometry(grid_sf))
cent_xy <- st_coordinates(grid_cent)
dist_shore_m <- as.numeric(st_distance(grid_cent, water_boundary))

grid_geom_meta <- tibble(
  id = grid_sf$id,
  x = cent_xy[, 1],
  y = cent_xy[, 2],
  dist_shore_m = dist_shore_m,
  eastern = grid_sf$id %in% EAST_IDS
)

# Queen contiguity matrix matching 04_spatial_vi_aggregation.R
layout <- unique(px[c("pixel_id", "grid_id", "x", "y")])
centres <- aggregate(cbind(x, y) ~ grid_id, layout, mean)
dx <- abs(outer(centres$x, centres$x, "-"))
dy <- abs(outer(centres$y, centres$y, "-"))
queen <- 1 * (dx <= 120 & dy <= 120 & (dx + dy > 0))
dimnames(queen) <- list(centres$grid_id, centres$grid_id)

# ------------------------------------------------------------------------------
# A. Zou et al. (2017, 2018) Water Body Frequency (WBF) Characterization
# ------------------------------------------------------------------------------
px_wbf <- px |>
  filter(!is.na(open_water)) |>
  group_by(pixel_id, grid_id, x, y) |>
  summarise(
    n_obs_19_25  = n(),
    wbf_ann_19_25 = mean(open_water),
    wbf_jja_19_25 = mean(open_water[month %in% 6L:8L]),
    n_obs_19_21  = sum(year %in% 2019:2021),
    wbf_ann_19_21 = mean(open_water[year %in% 2019:2021]),
    wbf_jja_19_21 = mean(open_water[year %in% 2019:2021 & month %in% 6L:8L]),
    n_obs_22_24  = sum(year %in% 2022:2024),
    wbf_ann_22_24 = mean(open_water[year %in% 2022:2024]),
    wbf_jja_22_24 = mean(open_water[year %in% 2022:2024 & month %in% 6L:8L]),
    wbf_ann_2022 = mean(open_water[year == 2022L]),
    wbf_ann_2023 = mean(open_water[year == 2023L]),
    wbf_ann_2024 = mean(open_water[year == 2024L]),
    wbf_jja_2022 = mean(open_water[year == 2022L & month %in% 6L:8L]),
    wbf_jja_2023 = mean(open_water[year == 2023L & month %in% 6L:8L]),
    wbf_jja_2024 = mean(open_water[year == 2024L & month %in% 6L:8L]),
    .groups = "drop"
  ) |>
  mutate(eastern = grid_id %in% EAST_IDS)

grid_wbf <- px_wbf |>
  group_by(grid_id) |>
  summarise(
    mean_wbf_ann_19_21 = mean(wbf_ann_19_21),
    mean_wbf_jja_19_21 = mean(wbf_jja_19_21),
    mean_wbf_ann_22_24 = mean(wbf_ann_22_24),
    mean_wbf_jja_22_24 = mean(wbf_jja_22_24),
    mean_wbf_ann_19_25 = mean(wbf_ann_19_25),
    mean_wbf_jja_19_25 = mean(wbf_jja_19_25),
    frac_ann75_22_24   = mean(wbf_ann_22_24 >= 0.75),
    frac_ann75_19_21   = mean(wbf_ann_19_21 >= 0.75),
    frac_jja25_22_24   = mean(wbf_jja_22_24 >= 0.25),
    frac_jja50_22_24   = mean(wbf_jja_22_24 >= 0.50),
    frac_jja75_22_24   = mean(wbf_jja_22_24 >= 0.75),
    frac_jja50_19_21   = mean(wbf_jja_19_21 >= 0.50),
    .groups = "drop"
  ) |>
  rename(id = grid_id) |>
  left_join(grid_geom_meta, by = "id")

write.csv(grid_wbf, file.path(OUT_DIR, "01_grid_zou_wbf_summary.csv"), row.names = FALSE)

# Sector-level threshold comparison across years & periods
sector_thresh <- px_wbf |>
  group_by(eastern) |>
  summarise(
    n_pixels = n(),
    med_wbf_ann_22_24 = median(wbf_ann_22_24),
    pct_ann_ge75_22_24 = 100 * mean(wbf_ann_22_24 >= 0.75),
    pct_ann_ge75_2022  = 100 * mean(wbf_ann_2022 >= 0.75),
    pct_ann_ge75_2023  = 100 * mean(wbf_ann_2023 >= 0.75),
    pct_ann_ge75_2024  = 100 * mean(wbf_ann_2024 >= 0.75),
    pct_ann_ge75_19_21 = 100 * mean(wbf_ann_19_21 >= 0.75),
    med_wbf_jja_22_24  = median(wbf_jja_22_24),
    pct_jja_ge25_22_24 = 100 * mean(wbf_jja_22_24 >= 0.25),
    pct_jja_ge50_22_24 = 100 * mean(wbf_jja_22_24 >= 0.50),
    pct_jja_ge75_22_24 = 100 * mean(wbf_jja_22_24 >= 0.75),
    pct_jja_ge50_2022  = 100 * mean(wbf_jja_2022 >= 0.50),
    pct_jja_ge50_2023  = 100 * mean(wbf_jja_2023 >= 0.50),
    pct_jja_ge50_2024  = 100 * mean(wbf_jja_2024 >= 0.50),
    pct_jja_ge50_19_21 = 100 * mean(wbf_jja_19_21 >= 0.50),
    .groups = "drop"
  ) |>
  mutate(sector = if_else(eastern, "Eastern 6 grids (96 px)", "Interior 34 grids (544 px)"), .before = 1L)

write.csv(sector_thresh, file.path(OUT_DIR, "02_sector_zou_wbf_thresholds.csv"), row.names = FALSE)
cat("=== A. ZOU WBF THRESHOLDS BY SECTOR ===\n")
print(sector_thresh, width = Inf)

# ------------------------------------------------------------------------------
# B. Non-Circular SEM Covariate Comparison (16 July-August dates & Table 2)
# ------------------------------------------------------------------------------
# Grid-date pure MNDWI metrics (spectrally independent of NIR/Red/Blue)
mndwi_grid_date <- px |>
  filter(year %in% 2022:2024) |>
  group_by(date, grid_id) |>
  summarise(
    n_mndwi = sum(is.finite(mndwi)),
    frac_mndwi_gt0 = if_else(n_mndwi == 16L, mean(mndwi > 0), NA_real_),
    mean_mndwi     = if_else(n_mndwi == 16L, mean(mndwi) / 10000, NA_real_),
    .groups = "drop"
  ) |>
  mutate(date = as.character(date)) |>
  rename(id = grid_id)

zou_grid_date <- gr |>
  filter(year %in% 2022:2024, n_classified == 16L) |>
  transmute(date = as.character(date), id = id, zou_owf_date = open_water_fraction)

ja_dates <- sort(unique(ref_mod$date[ref_mod$july_august]))
stopifnot(length(ja_dates) == 16L)

ja_data <- vi_dist |>
  filter(date %in% ja_dates) |>
  left_join(zou_grid_date, by = c("date", "id")) |>
  left_join(mndwi_grid_date, by = c("date", "id")) |>
  left_join(grid_wbf |> select(id, mean_wbf_jja_19_21, mean_wbf_jja_22_24, dist_shore_m), by = "id")

cov_specs <- tribble(
  ~model,                  ~cov_col,             ~independence_type,
  "1_Baseline_SEM",        NA_character_,        "None (LST only)",
  "2_SameDate_Zou_OWF",    "zou_owf_date",       "Same-date (uses MNDWI, NDVI, EVI)",
  "3_PreStudy_Zou_JJA_WBF","mean_wbf_jja_19_21", "Temporally independent (2019-2021)",
  "4_SameDate_MNDWI_gt0",  "frac_mndwi_gt0",     "Spectrally independent (Green, SWIR1)",
  "5_SameDate_Mean_MNDWI", "mean_mndwi",         "Spectrally independent continuous (Green, SWIR1)"
)

fit_sem_spec <- function(df_sub, response, sample_name, model_name, cov_col, indep_label) {
  df_sub <- df_sub |> arrange(id)
  if (!is.na(cov_col)) {
    df_sub <- df_sub |> filter(is.finite(.data[[cov_col]]))
  }
  ids <- as.character(df_sub$id)
  W <- queen[ids, ids, drop = FALSE]
  active <- rowSums(W) > 0
  df_sub <- df_sub[active, , drop = FALSE]
  W <- W[active, active, drop = FALSE]

  y <- df_sub[[response]]
  lst <- df_sub$LST_C

  base_row <- tibble(
    date = df_sub$date[1],
    VI = df_sub$VI[1],
    sample = sample_name,
    summary = response,
    model = model_name,
    independence = indep_label,
    table2 = df_sub$date[1] %in% TABLE2_DATES,
    n = nrow(df_sub),
    cor_lst_cov = NA_real_,
    vif_lst = NA_real_,
    lst_slope = NA_real_,
    lst_se = NA_real_,
    lst_p = NA_real_,
    lst_lo95 = NA_real_,
    lst_hi95 = NA_real_,
    cov_slope = NA_real_,
    cov_se = NA_real_,
    cov_p = NA_real_,
    lambda = NA_real_,
    aic_sem = NA_real_,
    resid_moran_p = NA_real_,
    status = "ok"
  )

  if (is.na(cov_col)) {
    X <- cbind(Intercept = 1, LST = lst)
    fit <- fit_sem_ml(y, X, W)
  } else {
    cov_v <- df_sub[[cov_col]]
    if (sd(cov_v) == 0) {
      base_row$status <- "not estimable: constant covariate"
      return(base_row)
    }
    X <- cbind(Intercept = 1, LST = lst, COV = cov_v)
    if (qr(X)$rank < ncol(X)) {
      base_row$status <- "not estimable: collinear design"
      return(base_row)
    }
    r_lc <- cor(lst, cov_v)
    base_row$cor_lst_cov <- r_lc
    base_row$vif_lst <- 1 / (1 - r_lc^2)
    fit <- tryCatch(fit_sem_ml(y, X, W), error = function(e) e)
    if (inherits(fit, "error")) {
      base_row$status <- paste("error:", conditionMessage(fit))
      return(base_row)
    }
    base_row$cov_slope <- unname(fit$beta["COV"])
    base_row$cov_se    <- unname(fit$se["COV"])
    base_row$cov_p     <- unname(fit$p["COV"])
  }

  base_row$lst_slope     <- unname(fit$beta["LST"])
  base_row$lst_se        <- unname(fit$se["LST"])
  base_row$lst_p         <- unname(fit$p["LST"])
  base_row$lst_lo95      <- base_row$lst_slope - 1.96 * base_row$lst_se
  base_row$lst_hi95      <- base_row$lst_slope + 1.96 * base_row$lst_se
  base_row$lambda        <- fit$lambda
  base_row$aic_sem       <- fit$aic_sem
  base_row$resid_moran_p <- fit$eps_p
  base_row
}

sem_cmp_list <- list()
for (dt in ja_dates) {
  for (v_nm in c("EVI", "NDVI")) {
    cell_all <- ja_data |> filter(date == dt, VI == v_nm)
    for (samp in c("all", "interior")) {
      sub_s <- if (samp == "interior") filter(cell_all, !eastern) else cell_all
      for (resp in c("pixel_mean", "pixel_median")) {
        for (k in seq_len(nrow(cov_specs))) {
          sem_cmp_list[[length(sem_cmp_list) + 1L]] <- fit_sem_spec(
            sub_s, resp, samp,
            cov_specs$model[k], cov_specs$cov_col[k], cov_specs$independence_type[k]
          )
        }
      }
    }
  }
}

sem_cmp <- bind_rows(sem_cmp_list)
# Join baseline AIC and baseline slope for delta_AIC and % slope change
base_lookup <- sem_cmp |>
  filter(model == "1_Baseline_SEM") |>
  select(date, VI, sample, summary, base_slope = lst_slope, base_aic = aic_sem)

sem_cmp <- sem_cmp |>
  left_join(base_lookup, by = c("date", "VI", "sample", "summary")) |>
  mutate(
    delta_aic_vs_base = aic_sem - base_aic,
    pct_slope_change  = if_else(abs(base_slope) > 1e-8, 100 * (lst_slope - base_slope) / base_slope, NA_real_)
  )

write.csv(sem_cmp, file.path(OUT_DIR, "03_sem_covariate_comparison_16dates.csv"), row.names = FALSE)
write.csv(filter(sem_cmp, table2), file.path(OUT_DIR, "04_sem_covariate_comparison_table2.csv"), row.names = FALSE)

sem_counts <- sem_cmp |>
  filter(summary == "pixel_mean") |>
  group_by(sample, VI, model) |>
  summarise(
    n_dates = n(),
    n_ok = sum(status == "ok"),
    n_lst_pos_p05 = sum(status == "ok" & lst_p < 0.05 & lst_slope > 0),
    n_lst_neg_p05 = sum(status == "ok" & lst_p < 0.05 & lst_slope < 0),
    n_cov_sig_p05 = sum(status == "ok" & !is.na(cov_p) & cov_p < 0.05),
    med_vif = median(vif_lst, na.rm = TRUE),
    max_vif = if (any(is.finite(vif_lst))) max(vif_lst, na.rm = TRUE) else NA_real_,
    med_delta_aic = median(delta_aic_vs_base, na.rm = TRUE),
    med_lst_slope = median(lst_slope, na.rm = TRUE),
    .groups = "drop"
  )
write.csv(sem_counts, file.path(OUT_DIR, "05_sem_covariate_summary_counts.csv"), row.names = FALSE)

cat("\n=== B. NON-CIRCULAR SEM COVARIATE COMPARISON (16 JUL-AUG DATES, PIXEL MEAN) ===\n")
print(sem_counts, n = 40, width = Inf)

cat("\n=== B2. TABLE 2 DATES (ALL GRIDS, PIXEL MEAN) ===\n")
sem_cmp |>
  filter(table2, sample == "all", summary == "pixel_mean") |>
  select(date, VI, model, lst_slope, lst_p, cov_p, vif_lst, delta_aic_vs_base, status) |>
  print(n = 60, width = Inf)

# ------------------------------------------------------------------------------
# C. Year-Round & Winter Gradient-Reversal + Shoreline Proximity Diagnostic
# ------------------------------------------------------------------------------
comp_dates <- gr |>
  filter(year %in% 2022:2024) |>
  group_by(date) |>
  summarise(n_ok = sum(n_ndvi == 16L & n_evi == 16L & n_lst == 16L), .groups = "drop") |>
  filter(n_ok == 40L) |>
  pull(date) |>
  sort()

stopifnot(length(comp_dates) == 102L)

yr_grid <- px |>
  filter(date %in% comp_dates) |>
  group_by(date, grid_id) |>
  summarise(
    ndvi = mean(ndvi) / 10000,
    evi  = mean(evi) / 10000,
    mndwi = mean(mndwi, na.rm = TRUE) / 10000,
    lst  = mean(kelvin) - 273.15,
    owf  = mean(open_water, na.rm = TRUE),
    .groups = "drop"
  ) |>
  rename(id = grid_id) |>
  left_join(grid_wbf |> select(id, x, y, dist_shore_m, eastern, mean_wbf_jja_19_21), by = "id")

yr_diag <- yr_grid |>
  group_by(date) |>
  summarise(
    year = year(first(date)),
    month = month(first(date)),
    DOY = yday(first(date)),
    mean_ndvi = mean(ndvi),
    mean_evi  = mean(evi),
    mean_mndwi = mean(mndwi),
    mean_lst  = mean(lst),
    mean_owf  = mean(owf),
    lst_east_minus_int = mean(lst[eastern]) - mean(lst[!eastern]),
    ndvi_east_minus_int = mean(ndvi[eastern]) - mean(ndvi[!eastern]),
    r_lst_ndvi   = cor(lst, ndvi),
    r_lst_evi    = cor(lst, evi),
    r_lst_mndwi  = cor(lst, mndwi),
    r_ndvi_mndwi = cor(ndvi, mndwi),
    r_lst_x      = cor(lst, x),
    r_ndvi_x     = cor(ndvi, x),
    r_mndwi_x    = cor(mndwi, x),
    r_lst_shore  = cor(lst, dist_shore_m),
    r_ndvi_shore = cor(ndvi, dist_shore_m),
    .groups = "drop"
  ) |>
  mutate(
    season = factor(
      case_when(
        month %in% c(12L, 1L, 2L) ~ "Winter (DJF)",
        month %in% 3L:5L          ~ "Spring (MAM)",
        month %in% 6L:8L          ~ "Summer (JJA)",
        TRUE                      ~ "Autumn (SON)"
      ),
      levels = c("Winter (DJF)", "Spring (MAM)", "Summer (JJA)", "Autumn (SON)")
    )
  )

write.csv(yr_diag, file.path(OUT_DIR, "06_yearround_gradient_and_shoreline_102dates.csv"), row.names = FALSE)

seas_grad_sum <- yr_diag |>
  group_by(season) |>
  summarise(
    n_dates = n(),
    med_mean_owf = median(mean_owf),
    med_lst_east_minus_int = median(lst_east_minus_int),
    med_ndvi_east_minus_int = median(ndvi_east_minus_int),
    med_r_lst_ndvi = median(r_lst_ndvi),
    med_r_lst_x = median(r_lst_x),
    med_r_ndvi_x = median(r_ndvi_x),
    med_r_lst_shore = median(r_lst_shore),
    med_r_ndvi_shore = median(r_ndvi_shore),
    med_r_lst_mndwi = median(r_lst_mndwi),
    pct_both_pos_x = 100 * mean(r_lst_x > 0 & r_ndvi_x > 0),
    pct_both_neg_x = 100 * mean(r_lst_x < 0 & r_ndvi_x < 0),
    .groups = "drop"
  )
write.csv(seas_grad_sum, file.path(OUT_DIR, "07_seasonal_gradient_summary.csv"), row.names = FALSE)

cat("\n=== C1. SEASONAL GRADIENT & SHORELINE SUMMARY (102 COMPLETE DATES) ===\n")
print(seas_grad_sum, width = Inf)

# Detailed Winter SEM diagnostics (testing dist_shore_m, mean_mndwi, pre-study WBF on all 18 winter dates + Mar 5 / Oct 16)
winter_and_flagged <- sort(unique(c(
  yr_diag$date[yr_diag$season == "Winter (DJF)"],
  as.Date(c("2023-03-05", "2023-10-16"))
)))

winter_sems <- map_dfr(winter_and_flagged, function(dt) {
  sub <- yr_grid |> filter(date == dt) |> arrange(id)
  W <- queen[as.character(sub$id), as.character(sub$id), drop = FALSE]
  m0 <- fit_sem_ml(sub$ndvi, cbind(Intercept = 1, LST = sub$lst), W)
  m_sh <- fit_sem_ml(sub$ndvi, cbind(Intercept = 1, LST = sub$lst, COV = sub$dist_shore_m), W)
  m_mn <- fit_sem_ml(sub$ndvi, cbind(Intercept = 1, LST = sub$lst, COV = sub$mndwi), W)
  m_pr <- fit_sem_ml(sub$ndvi, cbind(Intercept = 1, LST = sub$lst, COV = sub$mean_wbf_jja_19_21), W)
  tibble(
    date = as.character(dt),
    mean_lst = mean(sub$lst),
    mean_ndvi = mean(sub$ndvi),
    mean_owf = mean(sub$owf),
    r_lst_ndvi = cor(sub$lst, sub$ndvi),
    r_lst_shore = cor(sub$lst, sub$dist_shore_m),
    r_ndvi_shore = cor(sub$ndvi, sub$dist_shore_m),
    base_b = unname(m0$beta["LST"]),   base_p = unname(m0$p["LST"]),
    shore_b = unname(m_sh$beta["LST"]), shore_p = unname(m_sh$p["LST"]), shore_cov_p = unname(m_sh$p["COV"]),
    mndwi_b = unname(m_mn$beta["LST"]), mndwi_p = unname(m_mn$p["LST"]), mndwi_cov_p = unname(m_mn$p["COV"]),
    pre_b   = unname(m_pr$beta["LST"]), pre_p   = unname(m_pr$p["LST"]), pre_cov_p   = unname(m_pr$p["COV"])
  )
})
write.csv(winter_sems, file.path(OUT_DIR, "08_winter_sem_diagnostics.csv"), row.names = FALSE)
cat("\n=== C2. WINTER & REVIEWER-FLAGGED OUT-OF-SEASON SEM DIAGNOSTICS ===\n")
print(winter_sems |> filter(date %in% c("2022-01-06", "2023-02-25", "2023-03-05", "2023-10-16", "2023-12-02", "2023-12-03", "2024-12-12")), width = Inf)
cat("Winter (n=18) significant positive LST slopes (p<0.05):",
    "base =", sum(winter_sems$base_p[month(as.Date(winter_sems$date)) %in% c(12,1,2)] < 0.05 & winter_sems$base_b[month(as.Date(winter_sems$date)) %in% c(12,1,2)] > 0),
    "| +shore =", sum(winter_sems$shore_p[month(as.Date(winter_sems$date)) %in% c(12,1,2)] < 0.05 & winter_sems$shore_b[month(as.Date(winter_sems$date)) %in% c(12,1,2)] > 0),
    "| +mndwi =", sum(winter_sems$mndwi_p[month(as.Date(winter_sems$date)) %in% c(12,1,2)] < 0.05 & winter_sems$mndwi_b[month(as.Date(winter_sems$date)) %in% c(12,1,2)] > 0),
    "| +preWBF =", sum(winter_sems$pre_p[month(as.Date(winter_sems$date)) %in% c(12,1,2)] < 0.05 & winter_sems$pre_b[month(as.Date(winter_sems$date)) %in% c(12,1,2)] > 0), "\n")

# ------------------------------------------------------------------------------
# D1. Per-Grid M4 Observation Exclusion Rates (Section 3.3)
# ------------------------------------------------------------------------------
p120 <- read.csv("Results/phenology_M4_120m/pheno_M4.csv", stringsAsFactors = FALSE)
excl_grid <- p120 |>
  filter(VI == "EVI") |>
  mutate(eastern = id %in% EAST_IDS) |>
  group_by(id, eastern) |>
  summarise(
    total_obs_before = sum(n_before),
    total_obs_used   = sum(n),
    total_excluded   = sum(n_excluded),
    pct_excluded_3yr = 100 * total_excluded / total_obs_before,
    pct_excl_2022    = pct_excluded[year == 2022L],
    pct_excl_2023    = pct_excluded[year == 2023L],
    pct_excl_2024    = pct_excluded[year == 2024L],
    med_EVI_R2       = median(R2),
    .groups = "drop"
  ) |>
  arrange(desc(pct_excluded_3yr))

write.csv(excl_grid, file.path(OUT_DIR, "09_m4_per_grid_exclusion_rates.csv"), row.names = FALSE)
cat("\n=== D1. M4 PER-GRID EXCLUSION RATES (NDVI <= -0.2, DOY 60-335) ===\n")
excl_grid |>
  group_by(eastern) |>
  summarise(n_grids = n(), mean_pct_excl = mean(pct_excluded_3yr),
            med_pct_excl = median(pct_excluded_3yr),
            min_pct_excl = min(pct_excluded_3yr), max_pct_excl = max(pct_excluded_3yr),
            .groups = "drop") |>
  print(width = Inf)
cat("Top 10 grids by M4 exclusion rate:\n")
print(head(excl_grid, 10), width = Inf)

# ------------------------------------------------------------------------------
# D2. Zou-Stratified 30 m Phenology LMM Sensitivity (Non-Circular Stratification)
# ------------------------------------------------------------------------------
p30 <- read.csv("Results/phenology_M4_30m/pheno_M4.csv", stringsAsFactors = FALSE)
px_jja_yr <- px |>
  filter(year %in% 2022:2024, month %in% 6L:8L, !is.na(open_water)) |>
  group_by(pixel_id, year) |>
  summarise(wbf_jja_yr = mean(open_water), .groups = "drop")

p30_full <- p30 |>
  left_join(px_wbf |> select(pixel_id, wbf_jja_19_21, wbf_jja_22_24), by = c("id" = "pixel_id")) |>
  left_join(px_jja_yr, by = c("id" = "pixel_id", "year")) |>
  mutate(year_f = factor(year))

lmm_strata <- list(
  "30m_all_640px"              = p30_full,
  "30m_veg_preJJA_lt50"        = filter(p30_full, wbf_jja_19_21 < 0.50),
  "30m_veg_studyJJA_lt50"      = filter(p30_full, wbf_jja_22_24 < 0.50),
  "30m_veg_sameYrJJA_lt50"     = filter(p30_full, wbf_jja_yr < 0.50),
  "30m_legacy_R2_ge_0.7"       = filter(p30_full, R2 >= 0.70)
)

lmm_rows <- list()
for (st_nm in names(lmm_strata)) {
  for (v_nm in c("EVI", "NDVI")) {
    sub_v <- filter(lmm_strata[[st_nm]], VI == v_nm)
    for (met in c("SOS20", "EOS20", "LGS20")) {
      dat <- sub_v[is.finite(sub_v[[met]]), ]
      m <- lme(reformulate("year_f", response = met), random = ~ 1 | grid_id / id, data = dat, method = "REML")
      a <- anova(m)["year_f", ]
      cf <- summary(m)$tTable
      lmm_rows[[length(lmm_rows) + 1L]] <- tibble(
        stratum = st_nm, VI = v_nm, metric = met,
        n_obs = nrow(dat), n_pixels = n_distinct(dat$id),
        med_R2 = median(dat$R2, na.rm = TRUE),
        F_val = a[["F-value"]],
        p_val = pf(a[["F-value"]], a$numDF, a$denDF, lower.tail = FALSE),
        mean_2022 = cf["(Intercept)", "Value"],
        d23_vs_22 = cf["year_f2023", "Value"],
        d24_vs_22 = cf["year_f2024", "Value"]
      )
    }
  }
}
lmm_zou <- bind_rows(lmm_rows)
write.csv(lmm_zou, file.path(OUT_DIR, "10_phenology_30m_zou_stratified_lmm.csv"), row.names = FALSE)

cat("\n=== D2. ZOU-STRATIFIED 30 m PHENOLOGY LMMs (EVI) ===\n")
print(filter(lmm_zou, VI == "EVI"), n = 20, width = Inf)

# ------------------------------------------------------------------------------
# D3. Typhoon Khanun (Jul-Oct 2023) Zou Open-Water Extent Dynamics
# ------------------------------------------------------------------------------
wl_raw <- read.csv("data/input/river_water_level.csv", stringsAsFactors = FALSE, check.names = FALSE)
wl <- tibble(
  date = as.Date(wl_raw$date, format = "%m/%d/%Y"),
  wl_mean_m = as.numeric(wl_raw$mean_water_level),
  wl_max_m  = as.numeric(wl_raw$max_water_level)
)
typh_res <- read.csv("Results/weather_and_ancillary_analyses/07_typhoon_khanun_trajectory_deviation.csv", stringsAsFactors = FALSE) |>
  filter(scale == "120m_grid", VI == "NDVI") |>
  mutate(date = as.Date(date)) |>
  select(date, n_grids_m4 = n_units, med_ndvi_resid = med_residual)

typh_zou <- px |>
  filter(year == 2023L, between(DOY, 180L, 305L)) |>
  group_by(date, DOY) |>
  summarise(
    n_px_classified = sum(!is.na(open_water)),
    n_px_open_water = sum(open_water, na.rm = TRUE),
    pct_open_water  = if_else(n_px_classified > 0L, 100 * n_px_open_water / n_px_classified, NA_real_),
    pct_ow_interior = 100 * mean(open_water[!(grid_id %in% EAST_IDS)], na.rm = TRUE),
    pct_ow_eastern  = 100 * mean(open_water[grid_id %in% EAST_IDS], na.rm = TRUE),
    .groups = "drop"
  ) |>
  filter(n_px_classified >= 200L) |>
  left_join(wl, by = "date") |>
  left_join(typh_res, by = "date") |>
  arrange(date)

write.csv(typh_zou, file.path(OUT_DIR, "11_typhoon_khanun_zou_open_water.csv"), row.names = FALSE)
cat("\n=== D3. TYPHOON KHANUN 2023 ZOU OPEN-WATER DYNAMICS ===\n")
print(typh_zou, n = 30, width = Inf)

# ------------------------------------------------------------------------------
# D4. Spatial-Residual Check on 120 m Phenology LMMs (Section 3.3, Table 3)
#     Tests Level-0 and Level-1 LMM residuals for Queen Moran's I, and fits
#     exact paired within-grid year contrasts (eliminating grid random effect
#     b_g) with a Queen-contiguity ML Spatial Error Model (SEM).
# ------------------------------------------------------------------------------
p120_sp <- p120 |>
  left_join(grid_geom_meta |> select(id, x, y, eastern), by = "id") |>
  mutate(year_f = factor(year))

lmm_sp_rows <- list()
for (samp in c("120m_all_40", "120m_interior_34")) {
  for (vi in c("EVI", "NDVI")) {
    sub <- p120_sp |> filter(VI == vi)
    if (samp == "120m_interior_34") sub <- sub |> filter(!eastern)
    sub <- sub |> arrange(year, id)
    ids_u <- as.character(sort(unique(sub$id)))
    W <- queen[ids_u, ids_u, drop = FALSE]
    W_rs <- W / rowSums(W)

    for (met in c("SOS20", "EOS20", "LGS20")) {
      m_lmm <- lme(reformulate("year_f", response = met), random = ~ 1 | id, data = sub, method = "REML")
      cf_lmm <- summary(m_lmm)$tTable
      a_lmm  <- anova(m_lmm)["year_f", ]
      sub$r0 <- resid(m_lmm, level = 0)
      sub$r1 <- resid(m_lmm, level = 1)

      mi_r0 <- sapply(2022:2024, function(yr) {
        v <- sub |> filter(year == yr) |> arrange(id) |> pull(r0)
        m <- moran_global_analytic(v, W_rs)
        c(I = m$I, p = m$p)
      })
      mi_r1 <- sapply(2022:2024, function(yr) {
        v <- sub |> filter(year == yr) |> arrange(id) |> pull(r1)
        m <- moran_global_analytic(v, W_rs)
        c(I = m$I, p = m$p)
      })

      wide <- sub |>
        select(id, year, val = all_of(met)) |>
        pivot_wider(names_from = year, values_from = val) |>
        arrange(id)
      d23    <- wide$`2023` - wide$`2022`
      d24    <- wide$`2024` - wide$`2022`
      d24_23 <- wide$`2024` - wide$`2023`
      X1 <- matrix(1, nrow = nrow(wide), ncol = 1L, dimnames = list(NULL, "Intercept"))
      sem23    <- fit_sem_ml(d23,    X1, W)
      sem24    <- fit_sem_ml(d24,    X1, W)
      sem24_23 <- fit_sem_ml(d24_23, X1, W)
      mi_d23   <- moran_global_analytic(d23, W_rs)
      mi_d24   <- moran_global_analytic(d24, W_rs)

      lmm_sp_rows[[length(lmm_sp_rows) + 1L]] <- tibble(
        sample = samp, VI = vi, metric = met,
        lmm_F = a_lmm[["F-value"]], lmm_p = a_lmm[["p-value"]],
        max_r0_I = max(mi_r0["I", ]), min_r0_p = min(mi_r0["p", ]),
        max_r1_I = max(mi_r1["I", ]), min_r1_p = min(mi_r1["p", ]),
        lmm_d23 = cf_lmm["year_f2023", "Value"], lmm_se23 = cf_lmm["year_f2023", "Std.Error"], lmm_p23 = cf_lmm["year_f2023", "p-value"],
        d23_moran_I = mi_d23$I, d23_moran_p = mi_d23$p,
        sem_d23 = unname(sem23$beta[1]), sem_se23 = unname(sem23$se[1]), sem_p23 = unname(sem23$p[1]), sem_lam23 = sem23$lambda,
        lmm_d24 = cf_lmm["year_f2024", "Value"], lmm_se24 = cf_lmm["year_f2024", "Std.Error"], lmm_p24 = cf_lmm["year_f2024", "p-value"],
        d24_moran_I = mi_d24$I, d24_moran_p = mi_d24$p,
        sem_d24 = unname(sem24$beta[1]), sem_se24 = unname(sem24$se[1]), sem_p24 = unname(sem24$p[1]), sem_lam24 = sem24$lambda,
        sem_d24_23 = unname(sem24_23$beta[1]), sem_se24_23 = unname(sem24_23$se[1]), sem_p24_23 = unname(sem24_23$p[1]), sem_lam24_23 = sem24_23$lambda
      )
    }
  }
}
lmm_sp_df <- bind_rows(lmm_sp_rows)
write.csv(lmm_sp_df, file.path(OUT_DIR, "12_phenology_lmm_spatial_check.csv"), row.names = FALSE)
cat("\n=== D4. SPATIAL-RESIDUAL CHECK ON 120 m PHENOLOGY LMMs ===\n")
print(lmm_sp_df |> select(sample, VI, metric, max_r1_I, min_r1_p, sem_d23, sem_p23, sem_d24, sem_p24, sem_d24_23, sem_p24_23), n = 20, width = Inf)

# ------------------------------------------------------------------------------
# E. Diagnostic Figures (300 dpi)
# ------------------------------------------------------------------------------
# Fig A1: 30 m Spatial Maps of Zou WBF (Annual 2022-24 vs JJA 2022-24 vs Pre-study JJA 2019-21)
wbf_map_df <- px_wbf |>
  select(x, y,
         `Annual WBF (2022–2024)` = wbf_ann_22_24,
         `Summer JJA WBF (2022–2024)` = wbf_jja_22_24,
         `Pre-study JJA WBF (2019–2021)` = wbf_jja_19_21) |>
  pivot_longer(-c(x, y), names_to = "metric", values_to = "wbf") |>
  mutate(metric = factor(metric, levels = c(
    "Annual WBF (2022–2024)",
    "Summer JJA WBF (2022–2024)",
    "Pre-study JJA WBF (2019–2021)"
  )))

p_a1 <- ggplot(wbf_map_df, aes(x / 1000, y / 1000, fill = wbf)) +
  geom_tile(width = 0.03, height = 0.03) +
  facet_wrap(~ metric, nrow = 1) +
  coord_equal() +
  scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, 1), name = "Water body\nfrequency") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.grid = element_blank()) +
  labs(
    title = "Zou et al. (2017, 2018) Open-Surface Water Body Frequency (WBF) at 30 m",
    subtitle = "Annual WBF saturates >= 0.75 across vegetated interior grids; summer (JJA) WBF isolates persistent eastern open water",
    x = "UTM easting (km)", y = "UTM northing (km)"
  )
ggsave(file.path(OUT_DIR, "Fig_A1_zou_wbf_maps.png"), p_a1, width = 12, height = 4.6, dpi = 300, bg = "white")

# Fig A2: Non-circular SEM covariate comparison on Table 2 dates
t2_plot <- sem_cmp |>
  filter(table2, summary == "pixel_mean", status == "ok") |>
  mutate(
    model_lab = recode(model,
      "1_Baseline_SEM"         = "Baseline SEM (LST only)",
      "2_SameDate_Zou_OWF"     = "+ Same-date Zou OWF",
      "3_PreStudy_Zou_JJA_WBF" = "+ Pre-study 2019–2021 Zou JJA WBF",
      "4_SameDate_MNDWI_gt0"   = "+ Same-date MNDWI > 0 (no VI bands)",
      "5_SameDate_Mean_MNDWI"  = "+ Same-date mean MNDWI (continuous)"
    ),
    model_lab = factor(model_lab, levels = c(
      "Baseline SEM (LST only)",
      "+ Pre-study 2019–2021 Zou JJA WBF",
      "+ Same-date Zou OWF",
      "+ Same-date MNDWI > 0 (no VI bands)",
      "+ Same-date mean MNDWI (continuous)"
    )),
    sample_lab = if_else(sample == "all", "All grids (n = 39–40)", "Interior grids (n = 34)"),
    sig = lst_p < 0.05
  )

p_a2 <- ggplot(t2_plot, aes(x = date, y = lst_slope, color = model_lab, shape = sig)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey45") +
  geom_errorbar(aes(ymin = lst_lo95, ymax = lst_hi95), position = position_dodge(width = 0.72), width = 0.15, linewidth = 0.5) +
  geom_point(position = position_dodge(width = 0.72), size = 2.0) +
  scale_shape_manual(values = c("FALSE" = 1, "TRUE" = 16), labels = c("p >= 0.05", "p < 0.05"), name = "LST slope") +
  facet_grid(VI ~ sample_lab, scales = "free_y") +
  theme_bw(base_size = 10.5) +
  theme(legend.position = "bottom", axis.text.x = element_text(angle = 30, hjust = 1)) +
  guides(color = guide_legend(nrow = 2)) +
  labs(
    title = "Sensitivity of Peak-Season LST Slopes to Open-Water and MNDWI Covariates (Queen SEM)",
    subtitle = "Comparing same-date Zou OWF against temporally independent (2019–2021) and spectrally independent (MNDWI) controls",
    x = "Acquisition date", y = "LST slope (VI units per °C, ± 95% CI)", color = "Model"
  )
ggsave(file.path(OUT_DIR, "Fig_A2_sem_covariate_comparison.png"), p_a2, width = 12, height = 7.4, dpi = 300, bg = "white")

# Fig A3: Seasonal east-west gradient reversal across all 102 complete dates
grad_long <- yr_diag |>
  select(date, DOY, season,
         `r(LST, NDVI)` = r_lst_ndvi,
         `r(LST, Easting)` = r_lst_x,
         `r(NDVI, Easting)` = r_ndvi_x,
         `r(LST, MNDWI)` = r_lst_mndwi) |>
  pivot_longer(-c(date, DOY, season), names_to = "pair", values_to = "r") |>
  mutate(pair = factor(pair, levels = c("r(LST, NDVI)", "r(LST, Easting)", "r(NDVI, Easting)", "r(LST, MNDWI)")))

p_a3 <- ggplot(grad_long, aes(DOY, r, color = season)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey45") +
  geom_point(size = 2.0, alpha = 0.85) +
  geom_smooth(aes(group = 1), method = "loess", span = 0.4, se = FALSE, color = "black", linewidth = 0.7) +
  facet_wrap(~ pair, ncol = 2) +
  scale_color_manual(values = c("Winter (DJF)" = "#2C3E50", "Spring (MAM)" = "#27AE60",
                                "Summer (JJA)" = "#D35400", "Autumn (SON)" = "#8E44AD"), name = "Season") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom") +
  labs(
    title = "Seasonal Reversal of East–West Spatial Gradients Across All 102 Complete Landsat Dates",
    subtitle = "Both LST and NDVI flip from negative easting correlations in summer to positive in winter, maintaining positive r(LST, NDVI)",
    x = "Day of year (DOY)", y = "Across-grid Pearson correlation (r)"
  )
ggsave(file.path(OUT_DIR, "Fig_A3_seasonal_gradient_reversal.png"), p_a3, width = 10.5, height = 6.8, dpi = 300, bg = "white")

# Fig A4: Typhoon Khanun 2023 Zou open-water extent & outlet water level
wl_sub <- wl |> filter(between(date, as.Date("2023-07-01"), as.Date("2023-10-31")))
p_a4 <- ggplot() +
  geom_vline(xintercept = as.Date(c("2023-08-09", "2023-08-10")), linetype = 2, color = "firebrick", linewidth = 0.6) +
  geom_line(data = wl_sub, aes(date, wl_mean_m * 10, color = "Daily mean water level (m × 10)"), linewidth = 0.75, alpha = 0.8) +
  geom_line(data = typh_zou, aes(date, pct_open_water, color = "Zou open-water pixels (%)"), linewidth = 0.9) +
  geom_point(data = typh_zou, aes(date, pct_open_water, color = "Zou open-water pixels (%)"), size = 2.5) +
  scale_y_continuous(
    name = "Zou open-water area (% of classified 30 m pixels)",
    limits = c(0, 100),
    sec.axis = sec_axis(~ . / 10, name = "Outlet daily mean water level (m)")
  ) +
  scale_color_manual(values = c("Daily mean water level (m × 10)" = "#5DADE2",
                                "Zou open-water pixels (%)" = "#1B4F72"), name = NULL) +
  annotate("text", x = as.Date("2023-08-12"), y = 94, label = "Typhoon Khanun\n(Aug 9–10)", hjust = -0.05, size = 3.2, color = "firebrick") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom") +
  labs(
    title = "Zou Open-Water Fraction and Outlet Water Level Around Typhoon Khanun (Jul–Oct 2023)",
    subtitle = "Classified 30 m pixels (n >= 200 per date) show temporary flood expansion on 12 Aug and rapid drawdown recovery by 20 Aug",
    x = NULL
  )
ggsave(file.path(OUT_DIR, "Fig_A4_typhoon_zou_open_water.png"), p_a4, width = 10, height = 5.2, dpi = 300, bg = "white")

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("\nAll additional Zou analyses and figures written to:", normalizePath(OUT_DIR), "\n")
