# Reproducible random streams and locale for this standalone script.
RNGkind("L'Ecuyer-CMRG")
set.seed(42)
invisible(Sys.setlocale("LC_TIME", "C"))

# ==============================================================================
# 03_Beck_M4_phenology_pixel_and_grid.R
#
# Purpose:
#   Calculate Beck double-logistic phenology metrics under setting M4
#   (DOY 60–335, NDVI > -0.20, iters = 1, phenofit 0.3.11) for 2022–2024 on BOTH
#   (Manuscript Sections 2.4 & 3.3, Table 3, Figure S7):
#     (1) 120 m grid dataset  (40 grids  x 3 years x 2 VIs =   240 fits)
#     (2)  30 m pixel dataset (640 pixels x 3 years x 2 VIs = 3,840 fits)
#   and produce spatial GeoPackages, maps, and a 30 m vs. 120 m aggregation
#   comparison (within-grid heterogeneity & pixel-mean vs. grid-level metrics).
#
# Inputs (read-only; prefers Results/extracted_data/ from script 01, falling back to data/input/):
#   - VI_LST_grid_120m.csv  & data/input/Upo_wetland_grid.gpkg
#   - VI_LST_pixel_30m.csv  & Upo_wetland_pixels_30m.gpkg
#   - Results/phenology_M4/pheno_M4.csv (optional legacy reference check for 120 m)
#
# Outputs:
#   - Results/phenology_M4_120m/       (pheno_M4.csv, vi_phen.csv, fit/phen summaries,
#                               fit_status.csv, obs_M4.csv, pred_M4.csv,
#                               beck_M4.rds, Upo_phenology_M4_120m.gpkg, PNGs)
#   - Results/phenology_M4_30m/        (pheno_M4.csv, vi_phen.csv, fit/phen summaries,
#                               fit_status.csv, obs_M4.csv, pred_M4_daily.rds,
#                               Upo_phenology_M4_30m.gpkg, PNGs)
#   - Results/phenology_M4_comparison/ (scale summary, within-grid heterogeneity,
#                               pixel-mean vs. grid-level agreement & plots)
# ==============================================================================

suppressPackageStartupMessages({
  library(phenofit)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(lubridate)
  library(ggplot2)
  library(sf)
  library(parallel)
})

# ------------------------------------------------------------------------------
# 0. Global constants (setting M4 fitting parameters)
# ------------------------------------------------------------------------------
MIN_OBS <- 12L
YEARS   <- 2022:2024
PN      <- c("mn", "mx", "sos", "rsp", "eos", "rau")
N_CORES <- if (.Platform$OS.type == "windows") 1L else max(1L, min(10L, detectCores(logical = TRUE) - 2L))

if (as.character(packageVersion("phenofit")) != "0.3.11") {
  warning("Check parameter initialization in this phenofit version.")
}

# ------------------------------------------------------------------------------
# 1. Core phenology functions (20% amplitude and derivative-based timing metrics)
# ------------------------------------------------------------------------------
resolve_extracted <- function(name) {
  p <- file.path("Results/extracted_data", name)
  if (file.exists(p)) p else file.path("data/input", name)
}
get_phenology <- function(t, y, fraction = 0.2) {
  p <- which.max(y); peak <- t[p]; amp <- diff(range(y))
  threshold <- min(y) + fraction * amp
  i <- seq_len(length(y) - 1L)
  rising  <- which(head(y, -1L) < threshold  & tail(y, -1L) >= threshold & i < p)
  falling <- which(head(y, -1L) >= threshold & tail(y, -1L) < threshold  & i >= p)
  crossing <- function(j) t[j] + (threshold - y[j]) * (t[j + 1L] - t[j]) / (y[j + 1L] - y[j])
  sos <- if (length(rising))  crossing(tail(rising, 1L)) else NA_real_
  eos <- if (length(falling)) crossing(falling[1L])      else NA_real_

  d1 <- diff(y) / diff(t);   t1 <- head(t, -1L)  + diff(t) / 2
  d2 <- diff(d1) / diff(t1); t2 <- head(t1, -1L) + diff(t1) / 2
  extremum <- function(x, z, idx, positive = TRUE) {
    if (!length(idx)) return(NA_real_)
    j <- if (positive) idx[which.max(z[idx])] else idx[which.min(z[idx])]
    if ((positive && z[j] > 0) || (!positive && z[j] < 0)) x[j] else NA_real_
  }
  s1 <- extremum(t1, d1, which(t1 < peak))
  e1 <- extremum(t1, d1, which(t1 > peak), FALSE)
  s2 <- extremum(t2, d2, which(t2 < s1))
  e2 <- extremum(t2, d2, which(t2 > e1))

  tibble(
    min_VI = min(y), peak_VI = max(y), amplitude = amp, peak_DOY = peak,
    SOS20 = sos, EOS20 = eos, LGS20 = eos - sos,
    SOS_d1 = s1, EOS_d1 = e1, LGS_d1 = e1 - s1,
    SOS_d2 = s2, EOS_d2 = e2, LGS_d2 = e2 - s2
  )
}

get_event_gap <- function(t, event) {
  if (!is.finite(event)) return(NA_real_)
  before <- t[t <= event]; after <- t[t >= event]
  if (!length(before) || !length(after)) return(NA_real_)
  min(after) - max(before)
}

fit_beck_M4 <- function(dat, vi, keep_full_pred = TRUE) {
  dat0 <- dat |> filter(between(DOY, 60L, 335L), is.finite(NDVI), is.finite(.data[[vi]]))
  dat1 <- dat0 |> filter(NDVI > -0.2) |> arrange(DOY)
  t <- dat1$DOY; y <- dat1[[vi]]; n <- length(y)

  out <- tibble(
    VI = vi, setting = "M4",
    n_before = nrow(dat0), n = n,
    n_excluded = nrow(dat0) - n,
    pct_excluded = if (nrow(dat0)) 100 * (1 - n / nrow(dat0)) else NA_real_,
    first_DOY = if (n) min(t) else NA_real_,
    last_DOY  = if (n) max(t) else NA_real_,
    max_gap   = if (n > 1L) max(diff(t)) else NA_real_,
    status    = "insufficient observations",
    RMSE = NA_real_, MAE = NA_real_, R2 = NA_real_, NRMSE = NA_real_,
    par = list(NULL), phenology = list(NULL),
    prediction = list(NULL), observations = list(dat1)
  )
  if (n < MIN_OBS) return(out)
  if (diff(range(y)) <= 0) { out$status <- "constant time series"; return(out) }

  yr_val <- unique(dat$year)[1L]
  tout   <- seq(1, if (leap_year(yr_val)) 366 else 365, by = 0.1)
  fit    <- tryCatch(
    FitDL.Beck(y = y, t = t, tout = tout, w = rep(1, n), method = "nlminb", iters = 1L),
    error = function(e) e
  )
  if (inherits(fit, "error")) { out$status <- paste("fit failed:", conditionMessage(fit)); return(out) }

  cf <- tryCatch(fit$par["nlminb", PN], error = function(e) NULL)
  if (length(cf) != 6L || any(!is.finite(cf))) { out$status <- "invalid coefficients"; return(out) }

  yhat   <- doubleLog.Beck(cf, t)
  fitted <- doubleLog.Beck(cf, tout)
  if (any(!is.finite(c(yhat, fitted)))) { out$status <- "invalid predictions"; return(out) }

  residual  <- y - yhat
  out$RMSE  <- sqrt(mean(residual^2))
  out$MAE   <- mean(abs(residual))
  out$R2    <- 1 - sum(residual^2) / sum((y - mean(y))^2)
  out$NRMSE <- out$RMSE / diff(range(y))

  phen <- get_phenology(tout, fitted)
  for (event in c("SOS20", "EOS20", "SOS_d2", "EOS_d2")) {
    v <- phen[[event]]
    phen[[paste0(event, "_gap")]]          <- get_event_gap(t, v)
    phen[[paste0(event, "_extrapolated")]] <- if (is.finite(v)) v < min(t) || v > max(t) else NA
  }

  # Reconstruct version-specific default bounds (diagnostic only)
  b   <- tryCatch(phenofit:::init_Beck(phenofit::init_param(y, t, rep(1, n))), error = function(e) NULL)
  pos <- if (is.null(b)) rep(NA_real_, 6L) else (as.numeric(cf) - as.numeric(b$lower)) / (as.numeric(b$upper) - as.numeric(b$lower))
  at  <- setNames(abs(pos) <= 1e-4 | abs(pos - 1) <= 1e-4, PN)
  for (p in PN) phen[[paste0(p, "_boundary")]] <- at[[p]]
  phen$n_boundary      <- if (all(is.na(at))) NA_integer_ else sum(at, na.rm = TRUE)
  phen$rate_boundary   <- at[["rsp"]] | at[["rau"]]
  phen$timing_boundary <- at[["sos"]] | at[["eos"]]

  out$status    <- "fitted"
  out$par       <- list(cf)
  out$phenology <- list(phen)
  if (keep_full_pred) {
    out$prediction <- list(tibble(DOY = tout, fitted = fitted))
  } else {
    t_day <- seq(1L, if (leap_year(yr_val)) 366L else 365L, by = 1L)
    out$prediction <- list(tibble(DOY = t_day, fitted = doubleLog.Beck(cf, t_day)))
  }
  out$observations <- list(mutate(dat1, observed = y, fitted = yhat, residual = residual))
  out
}

# ------------------------------------------------------------------------------
# 2. Full M4 phenology runner for a given scale (120 m or 30 m)
# ------------------------------------------------------------------------------
run_phenology_M4 <- function(df_pheno, geom_sf, out_dir, scale_tag,
                             is_pixel = FALSE, meta_df = NULL) {
  t0 <- proc.time()
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  df_pheno <- df_pheno |> filter(year %in% YEARS) |> arrange(id, year, DOY)
  stopifnot(!anyDuplicated(df_pheno[c("id", "year", "DOY")]))

  all_ids <- sort(unique(df_pheno$id))
  uy_grid <- expand_grid(id = all_ids, year = YEARS)
  df_split <- split(df_pheno, paste(df_pheno$id, df_pheno$year, sep = "_"))

  cat(sprintf("\n==============================================================\n"))
  cat(sprintf("Running M4 phenology -> %s (%d units x 3 years x 2 VIs = %d fits)\n",
              out_dir, length(all_ids), nrow(uy_grid) * 2L))
  cat(sprintf("==============================================================\n"))

  fit_list <- mclapply(seq_len(nrow(uy_grid)), function(i) {
    id0 <- uy_grid$id[i]; yr0 <- uy_grid$year[i]
    dat <- df_split[[paste(id0, yr0, sep = "_")]]
    if (is.null(dat)) {
      dat <- tibble(id = id0, year = yr0, date = as.Date(character()), DOY = integer(), NDVI = numeric(), EVI = numeric())
    }
    bind_rows(
      fit_beck_M4(dat, "NDVI", keep_full_pred = !is_pixel),
      fit_beck_M4(dat, "EVI",  keep_full_pred = !is_pixel)
    ) |>
      mutate(id = id0, year = yr0, .before = 1L)
  }, mc.cores = N_CORES)

  beck_M4 <- bind_rows(fit_list)
  print(count(beck_M4, VI, year, status), n = Inf)
  write.csv(select(beck_M4, -par, -phenology, -prediction, -observations),
            file.path(out_dir, "fit_status.csv"), row.names = FALSE)
  if (!any(beck_M4$status == "fitted")) stop("No successful fits; inspect fit_status.csv")

  # Extract coefficients, metrics, predictions, observations
  pheno_M4 <- beck_M4 |>
    filter(status == "fitted") |>
    mutate(coefficients = map(par, ~ as_tibble_row(as.list(.x)))) |>
    select(-par, -prediction, -observations) |>
    unnest(coefficients) |>
    unnest(phenology) |>
    mutate(
      spring_duration      = 2 * log(9) / rsp,
      autumn_duration      = 2 * log(9) / rau,
      rate_ratio           = rau / rsp,
      SOS_limited_coverage = SOS20_gap > 32 | SOS20_extrapolated,
      EOS_limited_coverage = EOS20_gap > 32 | EOS20_extrapolated
    ) |>
    arrange(id, year, VI)

  if (!is.null(meta_df)) {
    pheno_M4 <- pheno_M4 |> left_join(meta_df, by = "id")
  }

  pred_M4 <- beck_M4 |> filter(status == "fitted") |> select(id, year, VI, prediction) |> unnest(prediction)
  obs_M4  <- beck_M4 |> filter(status == "fitted") |> select(VI, observations)         |> unnest(observations) |> select(id, year, VI, everything())

  # Summaries
  fit_summary_M4 <- beck_M4 |>
    group_by(VI, year) |>
    summarise(
      n_models    = n(),
      n_fitted    = sum(status == "fitted"),
      median_n    = median(n),
      median_R2   = median(R2, na.rm = TRUE),
      median_RMSE = median(RMSE, na.rm = TRUE),
      .groups = "drop"
    ) |>
    left_join(
      pheno_M4 |>
        group_by(VI, year) |>
        summarise(
          pct_rate_boundary   = 100 * mean(rate_boundary, na.rm = TRUE),
          pct_timing_boundary = 100 * mean(timing_boundary, na.rm = TRUE),
          median_SOS_gap      = median(SOS20_gap, na.rm = TRUE),
          median_EOS_gap      = median(EOS20_gap, na.rm = TRUE),
          .groups = "drop"
        ),
      by = c("VI", "year")
    )

  phen_summary_M4 <- pheno_M4 |>
    group_by(VI, year) |>
    summarise(
      across(
        c(SOS20, EOS20, LGS20, peak_DOY, peak_VI, amplitude),
        list(
          n      = ~ sum(is.finite(.x)),
          mean   = ~ mean(.x, na.rm = TRUE),
          sd     = ~ sd(.x, na.rm = TRUE),
          median = ~ median(.x, na.rm = TRUE),
          IQR    = ~ IQR(.x, na.rm = TRUE)
        )
      ),
      .groups = "drop"
    )

  print(fit_summary_M4, width = Inf)
  print(select(phen_summary_M4, VI, year, starts_with("SOS20_"), starts_with("EOS20_"), starts_with("LGS20_")), width = Inf)

  # Wide table (1 row per unit-year)
  vi_phen <- pheno_M4 |>
    select(
      id, year, VI, SOS20, EOS20, LGS20, SOS_d1, EOS_d1, LGS_d1, SOS_d2, EOS_d2, LGS_d2,
      peak_DOY, peak_VI, min_VI, amplitude, R2, RMSE, MAE, NRMSE, n,
      SOS20_gap, EOS20_gap, rate_boundary, timing_boundary
    ) |>
    pivot_wider(names_from = VI, values_from = -c(id, year, VI), names_glue = "{VI}_{.value}")
  vi_phen <- expand_grid(id = all_ids, year = YEARS) |> left_join(vi_phen, by = c("id", "year"))
  if (!is.null(meta_df)) {
    vi_phen <- vi_phen |> left_join(meta_df, by = "id")
  }

  # Save tables & objects
  write.csv(pheno_M4,        file.path(out_dir, "pheno_M4.csv"),        row.names = FALSE)
  write.csv(vi_phen,         file.path(out_dir, "vi_phen.csv"),         row.names = FALSE)
  write.csv(fit_summary_M4,  file.path(out_dir, "fit_summary_M4.csv"),  row.names = FALSE)
  write.csv(phen_summary_M4, file.path(out_dir, "phen_summary_M4.csv"), row.names = FALSE)
  write.csv(obs_M4,          file.path(out_dir, "obs_M4.csv"),          row.names = FALSE)

  if (!is_pixel) {
    saveRDS(beck_M4, file.path(out_dir, "beck_M4.rds"))
    write.csv(pred_M4, file.path(out_dir, "pred_M4.csv"), row.names = FALSE)
  } else {
    saveRDS(pred_M4, file.path(out_dir, "pred_M4_daily.rds"), compress = "xz")
  }

  # Spatial GeoPackage (wide by year for QGIS & GIS visualization)
  spatial_wide <- vi_phen |>
    select(id, year, EVI_SOS20, EVI_EOS20, EVI_LGS20, EVI_peak_DOY, EVI_R2,
           NDVI_SOS20, NDVI_EOS20, NDVI_LGS20, NDVI_peak_DOY, NDVI_R2) |>
    pivot_wider(names_from = year, values_from = -c(id, year), names_glue = "{.value}_{year}")
  gpkg_sf <- geom_sf |> left_join(spatial_wide, by = "id")
  gpkg_path <- file.path(out_dir, paste0("Upo_phenology_M4_", scale_tag, ".gpkg"))
  st_write(gpkg_sf, gpkg_path, delete_dsn = TRUE, quiet = TRUE)

  # Annual boxplot
  p_annual <- pheno_M4 |>
    select(id, year, VI, SOS20, EOS20, LGS20) |>
    pivot_longer(c(SOS20, EOS20, LGS20), names_to = "metric", values_to = "value") |>
    mutate(metric = factor(metric, levels = c("SOS20", "EOS20", "LGS20"))) |>
    ggplot(aes(factor(year), value, fill = VI)) +
    geom_boxplot(outlier.size = if (is_pixel) 0.5 else 1.2) +
    facet_wrap(~ metric, scales = "free_y") +
    labs(title = paste("Annual Aquatic Vegetation Phenology (M4,", scale_tag, ")"), x = "Year", y = "Days") +
    theme_bw()
  ggsave(file.path(out_dir, "annual_phenology.png"), p_annual, width = 10, height = 5, dpi = 300, bg = "white")

  # Spatial maps of SOS20, EOS20, LGS20 across 2022–2024 for EVI and NDVI
  lw <- if (is_pixel) 0.03 else 0.15
  for (vi in c("EVI", "NDVI")) {
    for (met in c("SOS20", "EOS20", "LGS20")) {
      map_df <- geom_sf |>
        left_join(pheno_M4 |> filter(VI == vi) |> select(id, year, val = all_of(met)), by = "id")
      p_map <- ggplot(map_df) +
        geom_sf(aes(fill = val), linewidth = lw) +
        facet_wrap(~ year, nrow = 1) +
        scale_fill_viridis_c(na.value = "grey80") +
        theme_bw() +
        theme(axis.text = element_blank(), axis.ticks = element_blank()) +
        labs(title = paste(vi, met, "(M4,", scale_tag, ")"), fill = if (met == "LGS20") "Days" else "DOY")
      ggsave(file.path(out_dir, paste0("map_", vi, "_", met, ".png")), p_map, width = 12, height = 4.5, dpi = 300, bg = "white")
    }
  }

  # Individual 40-grid curve panels for 120 m
  if (!is_pixel) {
    for (yr in YEARS) for (vi in c("NDVI", "EVI")) {
      obs_sub <- df_pheno |> filter(year == yr, is.finite(.data[[vi]])) |>
        mutate(retained = between(DOY, 60L, 335L) & is.finite(NDVI) & NDVI > -0.2)
      p_all <- ggplot() +
        geom_point(data = obs_sub, aes(DOY, .data[[vi]], color = retained), size = 0.8) +
        geom_line(data = filter(pred_M4, year == yr, VI == vi), aes(DOY, fitted), color = "steelblue") +
        scale_color_manual(values = c("TRUE" = "black", "FALSE" = "grey65")) +
        facet_wrap(~ id, ncol = 8) +
        labs(title = paste(vi, yr, "M4 (120 m grid)"), x = "Day of year", y = vi) +
        theme_bw()
      ggsave(file.path(out_dir, paste0(vi, "_", yr, ".png")), p_all, width = 14, height = 10, dpi = 300, bg = "white")
    }
  }

  cat(sprintf("Finished %s in %.1f s.\n", out_dir, (proc.time() - t0)[3]))
  invisible(list(
    pheno_M4        = pheno_M4,
    vi_phen         = vi_phen,
    fit_summary_M4  = fit_summary_M4,
    phen_summary_M4 = phen_summary_M4
  ))
}

# ------------------------------------------------------------------------------
# 3. Run M4 phenology for 120 m grids
# ------------------------------------------------------------------------------
grid_sf <- st_read("data/input/Upo_wetland_grid.gpkg", quiet = TRUE) |> select(id)

df_grid <- read.csv(resolve_extracted("VI_LST_grid_120m.csv"), stringsAsFactors = FALSE) |>
  mutate(
    date = as.Date(date),
    year = as.integer(year(date)),
    DOY  = as.integer(yday(date)),
    NDVI = if_else(n_ndvi == 16L, ndvi / 10000, NA_real_),
    EVI  = if_else(n_evi  == 16L, evi  / 10000, NA_real_)
  ) |>
  filter(year %in% YEARS) |>
  select(id, year, date, DOY, NDVI, EVI)

res_120m <- run_phenology_M4(
  df_pheno  = df_grid,
  geom_sf   = grid_sf,
  out_dir   = "Results/phenology_M4_120m",
  scale_tag = "120m",
  is_pixel  = FALSE
)

# Optional legacy reference check against Results/phenology_M4/pheno_M4.csv (if present)
ref_path <- "Results/phenology_M4/pheno_M4.csv"
if (file.exists(ref_path)) {
  ref_p <- read.csv(ref_path, stringsAsFactors = FALSE) |> arrange(id, year, VI)
  new_p <- res_120m$pheno_M4 |> arrange(id, year, VI)
  chk_cols <- c("SOS20", "EOS20", "LGS20", "SOS_d2", "EOS_d2", "LGS_d2", "peak_DOY", "peak_VI", "R2", "RMSE")
  diffs <- vapply(chk_cols, function(col) max(abs(new_p[[col]] - ref_p[[col]]), na.rm = TRUE), numeric(1L))
  cat("\n--- Verification: phenology_M4_120m vs phenology_M4 ---\n")
  print(diffs)
}

# ------------------------------------------------------------------------------
# 4. Run M4 phenology for 30 m pixels
# ------------------------------------------------------------------------------
px_sf <- st_read(resolve_extracted("Upo_wetland_pixels_30m.gpkg"), quiet = TRUE) |>
  rename(id = pixel_id)

px_meta <- px_sf |>
  st_drop_geometry() |>
  select(id, grid_id, sub_id, x, y)

df_pixel <- read.csv(resolve_extracted("VI_LST_pixel_30m.csv"), stringsAsFactors = FALSE) |>
  filter(year %in% YEARS) |>
  mutate(
    date = as.Date(date),
    year = as.integer(year),
    DOY  = as.integer(DOY),
    NDVI = ndvi / 10000,
    EVI  = evi  / 10000
  ) |>
  select(id = pixel_id, year, date, DOY, NDVI, EVI)

res_30m <- run_phenology_M4(
  df_pheno  = df_pixel,
  geom_sf   = px_sf |> select(id, grid_id),
  out_dir   = "Results/phenology_M4_30m",
  scale_tag = "30m",
  is_pixel  = TRUE,
  meta_df   = px_meta
)

# ------------------------------------------------------------------------------
# 5. Cross-scale comparison: 30 m pixel metrics vs. 120 m grid metrics
# ------------------------------------------------------------------------------
COMP_DIR <- "Results/phenology_M4_comparison"
dir.create(COMP_DIR, showWarnings = FALSE, recursive = TRUE)

# (a) Overall annual summary side-by-side
scale_summary <- bind_rows(
  res_120m$phen_summary_M4 |> mutate(scale = "120m_grid"),
  res_30m$phen_summary_M4  |> mutate(scale = "30m_pixel")
) |> select(scale, everything())
write.csv(scale_summary, file.path(COMP_DIR, "01_scale_phenology_summary.csv"), row.names = FALSE)

fit_comp <- bind_rows(
  res_120m$fit_summary_M4 |> mutate(scale = "120m_grid"),
  res_30m$fit_summary_M4  |> mutate(scale = "30m_pixel")
) |> select(scale, everything())
write.csv(fit_comp, file.path(COMP_DIR, "02_scale_fit_summary.csv"), row.names = FALSE)

# (b) Within-grid heterogeneity (across the 16 pixels inside each 120 m grid)
#     and comparison of pixel-mean vs. 120 m grid-level curve-fit phenology
px_by_grid <- res_30m$pheno_M4 |>
  group_by(grid_id, year, VI) |>
  summarise(
    n_px             = n(),
    px_SOS20_mean    = mean(SOS20, na.rm = TRUE),
    px_SOS20_median  = median(SOS20, na.rm = TRUE),
    px_SOS20_sd      = sd(SOS20, na.rm = TRUE),
    px_SOS20_iqr     = IQR(SOS20, na.rm = TRUE),
    px_EOS20_mean    = mean(EOS20, na.rm = TRUE),
    px_EOS20_median  = median(EOS20, na.rm = TRUE),
    px_EOS20_sd      = sd(EOS20, na.rm = TRUE),
    px_EOS20_iqr     = IQR(EOS20, na.rm = TRUE),
    px_LGS20_mean    = mean(LGS20, na.rm = TRUE),
    px_LGS20_median  = median(LGS20, na.rm = TRUE),
    px_LGS20_sd      = sd(LGS20, na.rm = TRUE),
    px_peak_DOY_mean = mean(peak_DOY, na.rm = TRUE),
    px_peak_VI_mean  = mean(peak_VI, na.rm = TRUE),
    px_R2_median     = median(R2, na.rm = TRUE),
    .groups = "drop"
  )

grid_vs_px <- res_120m$pheno_M4 |>
  select(grid_id = id, year, VI,
         grid_SOS20 = SOS20, grid_EOS20 = EOS20, grid_LGS20 = LGS20,
         grid_peak_DOY = peak_DOY, grid_peak_VI = peak_VI, grid_R2 = R2) |>
  left_join(px_by_grid, by = c("grid_id", "year", "VI")) |>
  mutate(
    diff_SOS20    = px_SOS20_mean    - grid_SOS20,
    diff_EOS20    = px_EOS20_mean    - grid_EOS20,
    diff_LGS20    = px_LGS20_mean    - grid_LGS20,
    diff_peak_DOY = px_peak_DOY_mean - grid_peak_DOY
  )
write.csv(grid_vs_px, file.path(COMP_DIR, "03_grid_vs_pixel_aggregation.csv"), row.names = FALSE)

agg_summary <- grid_vs_px |>
  group_by(VI, year) |>
  summarise(
    n_grids            = n(),
    r_SOS20            = cor(grid_SOS20, px_SOS20_mean, use = "complete.obs"),
    bias_SOS20_days    = mean(diff_SOS20, na.rm = TRUE),
    MAE_SOS20_days     = mean(abs(diff_SOS20), na.rm = TRUE),
    med_within_SOS_sd  = median(px_SOS20_sd, na.rm = TRUE),
    r_EOS20            = cor(grid_EOS20, px_EOS20_mean, use = "complete.obs"),
    bias_EOS20_days    = mean(diff_EOS20, na.rm = TRUE),
    MAE_EOS20_days     = mean(abs(diff_EOS20), na.rm = TRUE),
    med_within_EOS_sd  = median(px_EOS20_sd, na.rm = TRUE),
    r_LGS20            = cor(grid_LGS20, px_LGS20_mean, use = "complete.obs"),
    bias_LGS20_days    = mean(diff_LGS20, na.rm = TRUE),
    MAE_LGS20_days     = mean(abs(diff_LGS20), na.rm = TRUE),
    med_within_LGS_sd  = median(px_LGS20_sd, na.rm = TRUE),
    .groups = "drop"
  )
write.csv(agg_summary, file.path(COMP_DIR, "04_aggregation_agreement_summary.csv"), row.names = FALSE)

cat("\n--- 30 m Pixel-Mean vs. 120 m Grid-Level Phenology Agreement ---\n")
print(agg_summary, width = Inf)

# Scatter plot: 120 m grid vs. mean of 16 30 m pixels (highlighting Eastern grids)
EASTERN_GRIDS <- c(28L, 34L, 39L, 43L, 47L, 48L)
sc_df <- bind_rows(
  grid_vs_px |> transmute(grid_id, VI, year, metric = "SOS20", grid_val = grid_SOS20, px_mean = px_SOS20_mean, px_sd = px_SOS20_sd),
  grid_vs_px |> transmute(grid_id, VI, year, metric = "EOS20", grid_val = grid_EOS20, px_mean = px_EOS20_mean, px_sd = px_EOS20_sd),
  grid_vs_px |> transmute(grid_id, VI, year, metric = "LGS20", grid_val = grid_LGS20, px_mean = px_LGS20_mean, px_sd = px_LGS20_sd)
) |>
  mutate(
    metric = factor(metric, levels = c("SOS20", "EOS20", "LGS20")),
    sector = factor(
      if_else(grid_id %in% EASTERN_GRIDS, "Eastern grids (IDs 28,34,39,43,47,48)", "Other grids (n = 34)"),
      levels = c("Other grids (n = 34)", "Eastern grids (IDs 28,34,39,43,47,48)")
    )
  )

sc_other   <- sc_df |> filter(sector == "Other grids (n = 34)")
sc_eastern <- sc_df |> filter(sector != "Other grids (n = 34)")

p_sc <- ggplot(sc_df, aes(grid_val, px_mean)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey40") +
  geom_errorbar(
    data = sc_other,
    aes(ymin = px_mean - px_sd, ymax = px_mean + px_sd, color = factor(year)),
    alpha = 0.28, width = 0, linewidth = 0.4
  ) +
  geom_errorbar(
    data = sc_eastern,
    aes(ymin = px_mean - px_sd, ymax = px_mean + px_sd, color = factor(year)),
    alpha = 0.65, width = 0, linewidth = 0.6
  ) +
  geom_point(
    data = sc_other,
    aes(fill = factor(year), shape = sector),
    color = "grey30", size = 1.9, alpha = 0.78, stroke = 0.25
  ) +
  geom_point(
    data = sc_eastern,
    aes(fill = factor(year), shape = sector),
    color = "black", size = 2.7, alpha = 0.95, stroke = 0.75
  ) +
  geom_text(
    data = sc_eastern,
    aes(label = grid_id),
    nudge_x = 4.5, nudge_y = 3.5, size = 2.3, fontface = "bold",
    color = "black", check_overlap = TRUE, show.legend = FALSE
  ) +
  scale_shape_manual(values = c("Other grids (n = 34)" = 21, "Eastern grids (IDs 28,34,39,43,47,48)" = 24)) +
  guides(
    fill  = guide_legend(title = "Year", override.aes = list(shape = 21, size = 2.8, color = "black")),
    color = "none",
    shape = guide_legend(title = "Grid sector", override.aes = list(fill = "grey70", color = "black", size = 2.8))
  ) +
  facet_grid(VI ~ metric, scales = "free") +
  theme_bw() +
  theme(legend.position = "bottom", legend.box = "horizontal") +
  labs(
    title = "120 m Grid Phenology vs. Mean (± SD) of 16 Constituent 30 m Pixels (M4)",
    subtitle = "Triangles with black outline and numeric ID tags denote the 6 eastern-edge grids (IDs 28, 34, 39, 43, 47, 48)",
    x = "120 m grid-level estimate (DOY / days)",
    y = "Mean of 16 30 m pixel estimates (DOY / days)"
  )
ggsave(file.path(COMP_DIR, "05_grid_vs_pixel_scatter.png"), p_sc, width = 12, height = 7.2, dpi = 300, bg = "white")

cat("\nAll M4 phenology outputs written successfully.\n")
