# Reproducible random streams and locale for this standalone script.
RNGkind("L'Ecuyer-CMRG")
set.seed(42)
invisible(Sys.setlocale("LC_TIME", "C"))

# ==============================================================================
# 02_Beck_phenology_sensitivity_pixel_and_grid.R
#
# Purpose:
#   Run the full Beck double-logistic phenology sensitivity analysis across
#   seven preprocessing settings (M1–M7, phenofit 0.3.11) for BOTH
#   (Manuscript Sections 2.4 & 3.3, Table S1, Figure S1):
#     (1) 120 m grid dataset  (40 grids  x 3 years x 2 VIs x 7 settings =  1,680)
#     (2)  30 m pixel dataset (640 pixels x 3 years x 2 VIs x 7 settings = 26,880)
#
# Inputs (read-only; prefers Results/extracted_data/ from script 01, falling back to data/input/):
#   - VI_LST_grid_120m.csv  & data/input/Upo_wetland_grid.gpkg
#   - VI_LST_pixel_30m.csv  & Upo_wetland_pixels_30m.gpkg
#   - Results/sensitivity_analysis/10_model_assessment.csv (optional legacy reference check)
#
# Outputs:
#   - Results/sensitivity_analysis_120m/       (all 00–10 CSVs, 01–09 PNGs, RDS, sessionInfo)
#   - Results/sensitivity_analysis_30m/        (all 00–10 CSVs, 01–09 PNGs, RDS, sessionInfo)
#   - Results/sensitivity_analysis_comparison/ (30 m vs. 120 m side-by-side tables & plot)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(lubridate)
  library(ggplot2)
  library(sf)
  library(phenofit)
  library(parallel)
})

# ------------------------------------------------------------------------------
# 0. Global constants (preprocessing settings M1–M7 and evaluation parameters)
# ------------------------------------------------------------------------------
RUN_RATE_TEST <- TRUE
REF           <- "M2"
CORE          <- paste0("M", 1:6)
RATE_SETTINGS <- c("M2", "M4", "M6")
TOL           <- 1e-4
MIN_OBS       <- 12L
YEARS         <- 2022:2024
METRICS       <- c("SOS20", "EOS20", "LGS20", "SOS_d2", "EOS_d2", "LGS_d2")
EVENTS        <- c("SOS20", "EOS20", "SOS_d2", "EOS_d2")
PN            <- c("mn", "mx", "sos", "rsp", "eos", "rau")
EASTERN_GRIDS <- c(28L, 34L, 39L, 43L, 47L, 48L)

SETTINGS <- tibble(
  setting   = paste0("M", 1:7),
  doy_min   = c(92, 60, 1, 60, 60, 60, 60),
  doy_max   = c(304, 335, 366, 335, 335, 335, 335),
  threshold = c(-0.1, -0.1, -0.1, -0.2, -0.3, -Inf, -0.1),
  iters     = c(1L, 1L, 1L, 1L, 1L, 1L, 2L)
)

N_CORES <- if (.Platform$OS.type == "windows") 1L else max(1L, min(10L, detectCores(logical = TRUE) - 2L))

if (as.character(packageVersion("phenofit")) != "0.3.11") {
  warning("Check parameter initialization in this phenofit version.")
}

# ------------------------------------------------------------------------------
# 1. Helper functions (metric extraction, coverage gaps, and parameter diagnostics)
# ------------------------------------------------------------------------------
resolve_extracted <- function(name) {
  p <- file.path("Results/extracted_data", name)
  if (file.exists(p)) p else file.path("data/input", name)
}
med <- function(x) { x <- x[is.finite(x)]; if (length(x)) median(x) else NA_real_ }
q90 <- function(x) { x <- x[is.finite(x)]; if (length(x)) unname(quantile(x, 0.9)) else NA_real_ }
avg <- function(x) { x <- x[is.finite(x)]; if (length(x)) mean(x) else NA_real_ }
pct <- function(x) 100 * avg(as.numeric(x))

year_days <- function(y) {
  as.integer(as.Date(paste0(y + 1L, "-01-01")) - as.Date(paste0(y, "-01-01")))
}

get_cf <- function(x) {
  if (is.matrix(x)) x <- x["nlminb", ]
  if (length(x) != 6L || any(!is.finite(x))) return(setNames(rep(NA_real_, 6L), PN))
  if (!is.null(names(x)) && all(PN %in% names(x))) x <- x[PN]
  setNames(as.numeric(x), PN)
}

get_phenology <- function(t, y, fraction = 0.2) {
  empty <- as_tibble_row(as.list(setNames(rep(NA_real_, length(METRICS)), METRICS)))
  if (length(y) < 4L || any(!is.finite(y)) || diff(range(y)) <= 0) return(empty)
  p <- which.max(y); peak <- t[p]; th <- min(y) + fraction * diff(range(y))
  i <- seq_len(length(y) - 1L); a <- head(y, -1L); b <- tail(y, -1L)
  up <- which(a < th & b >= th & i < p)
  dn <- which(a >= th & b < th & i >= p)
  cross <- function(j) t[j] + (th - y[j]) * (t[j + 1L] - t[j]) / (y[j + 1L] - y[j])
  S <- if (length(up)) cross(tail(up, 1L)) else NA_real_
  E <- if (length(dn)) cross(dn[1L]) else NA_real_
  d1 <- diff(y) / diff(t); t1 <- head(t, -1L) + diff(t) / 2
  sp <- which(t1 < peak); au <- which(t1 > peak)
  s1 <- if (length(sp) && max(d1[sp]) > 0) t1[sp[which.max(d1[sp])]] else NA_real_
  e1 <- if (length(au) && min(d1[au]) < 0) t1[au[which.min(d1[au])]] else NA_real_
  d2 <- diff(d1) / diff(t1); t2 <- head(t1, -1L) + diff(t1) / 2
  sp <- which(t2 < s1); au <- which(t2 > e1)
  s2 <- if (length(sp) && max(d2[sp]) > 0) t2[sp[which.max(d2[sp])]] else NA_real_
  e2 <- if (length(au) && max(d2[au]) > 0) t2[au[which.max(d2[au])]] else NA_real_
  tibble(SOS20 = S, EOS20 = E, LGS20 = E - S, SOS_d2 = s2, EOS_d2 = e2, LGS_d2 = e2 - s2)
}

get_bounds <- function(t_obs, y_obs) {
  e <- phenofit::init_param(y_obs, t_obs, rep(1, length(y_obs)))
  b <- phenofit:::init_Beck(e)
  list(
    lower = setNames(as.numeric(b$lower), PN),
    upper = setNames(as.numeric(b$upper), PN),
    prior = b$prior
  )
}

coverage_one <- function(t_obs, event) {
  t_obs <- sort(unique(t_obs[is.finite(t_obs)]))
  a <- t_obs[t_obs <= event]; b <- t_obs[t_obs >= event]
  prev <- if (is.finite(event) && length(a)) max(a) else NA_real_
  next_day <- if (is.finite(event) && length(b)) min(b) else NA_real_
  gap <- next_day - prev
  tibble(
    previous_DOY = prev,
    next_DOY     = next_day,
    bracket_gap  = gap,
    coverage     = case_when(
      !is.finite(event) ~ "Undefined",
      is.na(gap)        ~ "Extrapolated",
      gap <= 16         ~ "Good",
      gap <= 32         ~ "Moderate",
      gap <= 48         ~ "Limited",
      TRUE              ~ "Very limited"
    )
  )
}

# Fit one unit-year across both VIs and all 7 settings (M1–M7)
fit_unit_year <- function(dat_uy, id_val, yr_val, settings_df) {
  tout <- seq(1, year_days(yr_val), by = 0.1)
  res_list <- vector("list", 2L * nrow(settings_df))
  k <- 0L

  for (vi in c("NDVI", "EVI")) {
    # Common M2 reference observation set for common_RMSE
    m2_idx <- which(
      dat_uy$DOY >= 60 & dat_uy$DOY <= 335 &
      is.finite(dat_uy$NDVI) & is.finite(dat_uy[[vi]]) &
      dat_uy$NDVI > -0.1
    )
    t_m2 <- dat_uy$DOY[m2_idx]
    y_m2 <- dat_uy[[vi]][m2_idx]

    for (si in seq_len(nrow(settings_df))) {
      k <- k + 1L
      st <- settings_df$setting[si]
      idx <- which(
        dat_uy$DOY >= settings_df$doy_min[si] &
        dat_uy$DOY <= settings_df$doy_max[si] &
        is.finite(dat_uy$NDVI) &
        is.finite(dat_uy[[vi]]) &
        dat_uy$NDVI > settings_df$threshold[si]
      )
      t_obs <- dat_uy$DOY[idx]
      y_obs <- dat_uy[[vi]][idx]
      n_obs <- length(y_obs)

      status_val <- "insufficient observations"
      cf_val     <- NULL
      R2_val     <- NA_real_
      RMSE_val   <- NA_real_
      cRMSE_val  <- NA_real_
      phen_val   <- as_tibble_row(as.list(setNames(rep(NA_real_, length(METRICS)), METRICS)))

      if (n_obs >= MIN_OBS) {
        if (diff(range(y_obs)) <= 0) {
          status_val <- "constant time series"
        } else {
          fit <- tryCatch(
            phenofit::FitDL.Beck(
              y = y_obs, t = t_obs, tout = tout,
              w = rep(1, n_obs), method = "nlminb",
              iters = settings_df$iters[si]
            ),
            error = function(e) e
          )
          if (inherits(fit, "error")) {
            status_val <- paste("fit failed:", conditionMessage(fit))
          } else {
            cf_try <- tryCatch(fit$par["nlminb", PN], error = function(e) NULL)
            if (length(cf_try) != 6L || any(!is.finite(cf_try))) {
              status_val <- "invalid coefficients"
            } else {
              cf_named <- setNames(as.numeric(cf_try), PN)
              yhat   <- phenofit::doubleLog.Beck(cf_named, t_obs)
              fitted <- phenofit::doubleLog.Beck(cf_named, tout)
              if (any(!is.finite(c(yhat, fitted)))) {
                status_val <- "invalid predictions"
              } else {
                resid <- y_obs - yhat
                RMSE_val <- sqrt(mean(resid^2))
                denom <- sum((y_obs - mean(y_obs))^2)
                R2_val <- if (denom > 0) 1 - sum(resid^2) / denom else NA_real_
                if (length(y_m2) > 0L) {
                  yhat_m2 <- phenofit::doubleLog.Beck(cf_named, t_m2)
                  cRMSE_val <- if (all(is.finite(yhat_m2))) sqrt(mean((y_m2 - yhat_m2)^2)) else NA_real_
                }
                phen_val   <- get_phenology(tout, fitted)
                cf_val     <- cf_named
                status_val <- "fitted"
              }
            }
          }
        }
      }

      res_list[[k]] <- bind_cols(
        tibble(
          id          = id_val,
          year        = yr_val,
          VI          = vi,
          setting     = st,
          status      = status_val,
          n           = n_obs,
          R2          = R2_val,
          RMSE        = RMSE_val,
          common_RMSE = cRMSE_val,
          par         = list(cf_val)
        ),
        phen_val
      )
    }
  }
  bind_rows(res_list)
}

# ------------------------------------------------------------------------------
# 2. Complete sensitivity pipeline for a given scale (120 m or 30 m)
# ------------------------------------------------------------------------------
run_sensitivity_pipeline <- function(df_pheno, geom_sf, eastern_ids, out_dir,
                                     unit_label = "grids",
                                     eastern_label = "Eastern grids",
                                     other_label = "Other grids") {
  t_start <- proc.time()
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  write_table <- function(x, name) write.csv(x, file.path(out_dir, paste0(name, ".csv")), row.names = FALSE)
  save_plot   <- function(p, name, w = 11, h = 9) ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")

  keys <- c("id", "year", "VI", "setting")
  D <- df_pheno |> filter(year %in% YEARS) |> arrange(id, year, DOY)
  stopifnot(!anyDuplicated(D[c("id", "year", "DOY")]))

  all_ids <- sort(unique(D$id))
  n_units <- length(all_ids)
  cat(sprintf("\n==============================================================\n"))
  cat(sprintf("Running sensitivity analysis -> %s (%d %s, %d cores)\n",
              out_dir, n_units, unit_label, N_CORES))
  cat(sprintf("==============================================================\n"))

  # Pre-split D by (id, year) for O(1) lookup across all steps
  uy_grid <- expand_grid(id = all_ids, year = YEARS)
  D_split <- split(D, paste(D$id, D$year, sep = "_"))

  get_obs_fast <- function(id0, yr, vi, st_idx) {
    dat <- D_split[[paste(id0, yr, sep = "_")]]
    if (is.null(dat)) return(list(t = numeric(0), y = numeric(0)))
    idx <- which(
      dat$DOY >= SETTINGS$doy_min[st_idx] &
      dat$DOY <= SETTINGS$doy_max[st_idx] &
      is.finite(dat$NDVI) &
      is.finite(dat[[vi]]) &
      dat$NDVI > SETTINGS$threshold[st_idx]
    )
    list(t = dat$DOY[idx], y = dat[[vi]][idx])
  }

  # 0. Fit M1–M7 in parallel across (id, year)
  t0 <- proc.time()
  fit_list <- mclapply(seq_len(nrow(uy_grid)), function(idx) {
    id0 <- uy_grid$id[idx]
    yr0 <- uy_grid$year[idx]
    dat <- D_split[[paste(id0, yr0, sep = "_")]]
    if (is.null(dat)) dat <- tibble(id = id0, year = yr0, date = as.Date(character()), DOY = integer(), NDVI = numeric(), EVI = numeric())
    fit_unit_year(dat, id0, yr0, SETTINGS)
  }, mc.cores = N_CORES)
  J <- bind_rows(fit_list)
  stopifnot(
    nrow(J) == n_units * length(YEARS) * 2L * nrow(SETTINGS),
    !anyDuplicated(J[keys])
  )
  cat(sprintf("[Step 0] Fitted %d models in %.1f s (fitted: %.2f%%)\n",
              nrow(J), (proc.time() - t0)[3], 100 * mean(J$status == "fitted")))

  # 1. Reconstruct coefficients and phenology tables
  cf_mat <- t(vapply(seq_len(nrow(J)), function(i) {
    if (isTRUE(J$status[i] == "fitted")) get_cf(J$par[[i]]) else setNames(rep(NA_real_, 6L), PN)
  }, numeric(6L)))
  colnames(cf_mat) <- PN

  C <- J |>
    select(all_of(keys), status) |>
    bind_cols(as_tibble(cf_mat)) |>
    mutate(
      spring_duration = 2 * log(9) / rsp,
      autumn_duration = 2 * log(9) / rau,
      rate_ratio      = rau / rsp
    )

  P <- J |> select(all_of(keys), all_of(METRICS))
  L <- P |> pivot_longer(all_of(METRICS), names_to = "metric", values_to = "estimate")

  # 2. Fit diagnostics
  fit_summary <- J |>
    group_by(setting, VI, year) |>
    summarise(
      n_models           = n(),
      n_fitted           = sum(status == "fitted", na.rm = TRUE),
      pct_fitted         = 100 * n_fitted / n_models,
      median_n           = med(n),
      median_R2          = med(R2),
      median_RMSE        = med(RMSE),
      median_common_RMSE = med(common_RMSE),
      .groups = "drop"
    )
  write_table(fit_summary, "01_fit_summary")
  p <- fit_summary |>
    select(setting, VI, year, median_n, median_R2, median_common_RMSE) |>
    pivot_longer(starts_with("median"), names_to = "metric") |>
    ggplot(aes(setting, value, color = factor(year), group = year)) +
    geom_point() + geom_line() +
    facet_grid(metric ~ VI, scales = "free_y") +
    theme_bw() + labs(color = "Year", y = NULL)
  save_plot(p, "01_fit_summary")

  # 3. Paired differences from M2
  ref <- L |> filter(setting == REF) |> select(id, year, VI, metric, reference = estimate)
  PD <- L |>
    filter(setting != REF) |>
    left_join(ref, by = c("id", "year", "VI", "metric")) |>
    mutate(difference = estimate - reference)
  phen_sensitivity <- PD |>
    group_by(setting, VI, year, metric) |>
    summarise(
      n_pairs               = sum(is.finite(difference)),
      median_difference     = med(difference),
      median_abs_difference = med(abs(difference)),
      MAE                   = avg(abs(difference)),
      Q90                   = q90(abs(difference)),
      pct_within_7          = pct(abs(difference) <= 7),
      pct_within_14         = pct(abs(difference) <= 14),
      .groups = "drop"
    )
  write_table(phen_sensitivity, "02_paired_sensitivity")
  p <- PD |>
    filter(metric %in% METRICS[1:3]) |>
    ggplot(aes(setting, difference)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -7, ymax = 7, fill = "grey90") +
    geom_hline(yintercept = 0, linetype = 2) +
    geom_hline(yintercept = c(-14, 14), linetype = 3) +
    geom_boxplot(outlier.size = 0.5) +
    facet_grid(VI + metric ~ year) +
    theme_bw() + labs(y = "Difference from M2 (days)")
  save_plot(p, "02_paired_sensitivity")

  # 4. Reference-free stability across M1–M6
  phen_stability <- L |>
    filter(setting %in% CORE) |>
    group_by(id, year, VI, metric) |>
    summarise(
      n_settings  = sum(is.finite(estimate)),
      median_days = med(estimate),
      range_days  = if (n_settings >= 2L) diff(range(estimate[is.finite(estimate)])) else NA_real_,
      IQR_days    = if (n_settings >= 2L) IQR(estimate[is.finite(estimate)]) else NA_real_,
      .groups = "drop"
    ) |>
    mutate(
      stability = case_when(
        n_settings < length(CORE) ~ "Incomplete",
        range_days <= 7           ~ "High",
        range_days <= 14          ~ "Moderate",
        range_days <= 30          ~ "Low",
        TRUE                      ~ "Very low"
      )
    )
  write_table(phen_stability, "03_grid_stability")
  stability_summary <- phen_stability |>
    group_by(VI, year, metric) |>
    summarise(
      n              = n(),
      median_range   = med(range_days),
      median_IQR     = med(IQR_days),
      pct_high       = pct(stability == "High"),
      pct_moderate   = pct(stability == "Moderate"),
      pct_low        = pct(stability == "Low"),
      pct_very_low   = pct(stability == "Very low"),
      pct_incomplete = pct(stability == "Incomplete"),
      .groups = "drop"
    )
  write_table(stability_summary, "03_stability_summary")
  p <- phen_stability |>
    filter(metric %in% METRICS[1:3]) |>
    mutate(stability = factor(stability, levels = c("High", "Moderate", "Low", "Very low", "Incomplete"))) |>
    ggplot(aes(factor(year), fill = stability)) +
    geom_bar(position = "fill") +
    facet_grid(metric ~ VI) +
    scale_y_continuous(labels = scales::label_percent()) +
    theme_bw() + labs(x = "Year", y = paste("Proportion of", unit_label))
  save_plot(p, "03_stability")

  # 5. Agreement with other settings on complete matched groups only (vectorized)
  core_wide <- L |>
    filter(setting %in% CORE) |>
    pivot_wider(names_from = setting, values_from = estimate)
  mat_core <- as.matrix(core_wide[, CORE])
  complete_row <- rowSums(is.finite(mat_core)) == length(CORE)
  dis_mat <- matrix(NA_real_, nrow = nrow(mat_core), ncol = length(CORE))
  colnames(dis_mat) <- CORE
  if (any(complete_row)) {
    sub_m <- mat_core[complete_row, , drop = FALSE]
    for (j in seq_along(CORE)) {
      diffs <- abs(sub_m[, -j, drop = FALSE] - sub_m[, j])
      dis_mat[complete_row, j] <- apply(diffs, 1L, median)
    }
  }
  consensus <- bind_cols(core_wide[, c("id", "year", "VI", "metric")], as_tibble(dis_mat)) |>
    pivot_longer(all_of(CORE), names_to = "setting", values_to = "disagreement")
  consensus_summary <- consensus |>
    group_by(setting, VI, year, metric) |>
    summarise(
      n                   = sum(is.finite(disagreement)),
      median_disagreement = med(disagreement),
      Q90                 = q90(disagreement),
      .groups = "drop"
    )
  write_table(consensus_summary, "04_consensus")
  heat <- function(dat, x, y, z, lab) {
    ggplot(dat, aes(x = .data[[x]], y = .data[[y]], fill = .data[[z]])) +
      geom_tile(color = "white") +
      geom_text(aes(label = round(.data[[z]], 1)), size = 3) +
      facet_grid(VI ~ year) +
      scale_fill_gradient(low = "white", high = "firebrick", na.value = "grey80") +
      theme_bw() + labs(fill = lab, x = NULL, y = NULL)
  }
  save_plot(heat(filter(consensus_summary, metric %in% METRICS[1:3]), "setting", "metric", "median_disagreement", "Days"), "04_consensus")

  # 6. Reconstruct initial bounds (M1–M6; M7 excluded)
  t6 <- proc.time()
  C_core <- C |> filter(setting %in% CORE)
  st_map <- setNames(seq_len(nrow(SETTINGS)), SETTINGS$setting)
  B_list <- mclapply(seq_len(nrow(C_core)), function(i) {
    id0 <- C_core$id[i]; yr0 <- C_core$year[i]; vi0 <- C_core$VI[i]; st0 <- C_core$setting[i]
    o <- get_obs_fast(id0, yr0, vi0, st_map[[st0]])
    b <- if (length(o$t) >= 2L && diff(range(o$t)) > 0) tryCatch(get_bounds(o$t, o$y), error = function(e) NULL) else NULL
    lo <- if (is.null(b)) rep(NA_real_, 6L) else b$lower
    hi <- if (is.null(b)) rep(NA_real_, 6L) else b$upper
    est <- as.numeric(C_core[i, PN])
    tibble(id = id0, year = yr0, VI = vi0, setting = st0, parameter = PN, estimate = est, lower = as.numeric(lo), upper = as.numeric(hi))
  }, mc.cores = N_CORES)
  B <- bind_rows(B_list) |>
    mutate(
      position    = if_else(upper > lower, (estimate - lower) / (upper - lower), NA_real_),
      at_lower    = abs(position) <= TOL,
      at_upper    = abs(position - 1) <= TOL,
      at_boundary = at_lower | at_upper,
      outside     = position < -TOL | position > 1 + TOL
    )
  write_table(B, "05_parameter_diagnostics")
  boundary_summary <- B |>
    group_by(setting, VI, year, parameter) |>
    summarise(
      n            = sum(is.finite(position)),
      pct_lower    = pct(at_lower),
      pct_upper    = pct(at_upper),
      pct_boundary = pct(at_boundary),
      pct_outside  = pct(outside),
      .groups = "drop"
    )
  write_table(boundary_summary, "05_boundary_summary")
  save_plot(heat(boundary_summary, "setting", "parameter", "pct_boundary", "Boundary (%)"), "05_boundaries")
  cat(sprintf("[Step 6] Parameter boundary diagnostics done in %.1f s\n", (proc.time() - t6)[3]))

  # 7. Observation support around fitted dates
  t7 <- proc.time()
  P_ev <- P |> select(all_of(keys), all_of(EVENTS))
  cov_list <- mclapply(seq_len(nrow(P_ev)), function(i) {
    id0 <- P_ev$id[i]; yr0 <- P_ev$year[i]; vi0 <- P_ev$VI[i]; st0 <- P_ev$setting[i]
    o <- get_obs_fast(id0, yr0, vi0, st_map[[st0]])
    map_dfr(EVENTS, function(ev) {
      est <- P_ev[[ev]][i]
      bind_cols(tibble(id = id0, year = yr0, VI = vi0, setting = st0, metric = ev, estimate = est), coverage_one(o$t, est))
    })
  }, mc.cores = N_CORES)
  event_coverage <- bind_rows(cov_list)
  coverage_summary <- event_coverage |>
    group_by(setting, VI, year, metric) |>
    summarise(
      n                = n(),
      median_gap       = med(bracket_gap),
      pct_good         = pct(coverage == "Good"),
      pct_moderate     = pct(coverage == "Moderate"),
      pct_limited      = pct(coverage %in% c("Limited", "Very limited")),
      pct_extrapolated = pct(coverage == "Extrapolated"),
      pct_undefined    = pct(coverage == "Undefined"),
      .groups = "drop"
    )
  write_table(event_coverage, "06_event_coverage")
  write_table(coverage_summary, "06_coverage_summary")
  p <- event_coverage |>
    filter(metric %in% EVENTS[1:2]) |>
    mutate(coverage = factor(coverage, levels = c("Good", "Moderate", "Limited", "Very limited", "Extrapolated", "Undefined"))) |>
    ggplot(aes(setting, fill = coverage)) +
    geom_bar(position = "fill") +
    facet_grid(VI + metric ~ year) +
    scale_y_continuous(labels = scales::label_percent()) +
    theme_bw() + labs(y = "Proportion of estimates")
  save_plot(p, "06_coverage")
  cat(sprintf("[Step 7] Observation coverage diagnostics done in %.1f s\n", (proc.time() - t7)[3]))

  # 8. Spatial sensitivity
  regional <- phen_stability |>
    mutate(region = if_else(id %in% eastern_ids, eastern_label, other_label)) |>
    group_by(region, VI, year, metric) |>
    summarise(
      n              = n(),
      median_range   = med(range_days),
      pct_low        = pct(stability %in% c("Low", "Very low")),
      pct_incomplete = pct(stability == "Incomplete"),
      .groups = "drop"
    )
  write_table(regional, "07_regional_sensitivity")
  if (!is.null(geom_sf) && inherits(geom_sf, "sf")) {
    p <- geom_sf |>
      left_join(filter(phen_stability, metric %in% EVENTS[1:2]), by = "id") |>
      ggplot() +
      geom_sf(aes(fill = range_days), linewidth = if (n_units > 100L) 0.03 else 0.15) +
      facet_grid(VI + metric ~ year) +
      scale_fill_viridis_c(na.value = "grey80") +
      theme_bw() + labs(fill = "Range (days)")
    save_plot(p, "07_spatial_sensitivity")
  }

  # 9. Seasonal residuals on a common observation set (DOY 60–335, all finite VI)
  O <- D |>
    filter(between(DOY, 60L, 335L)) |>
    pivot_longer(c(NDVI, EVI), names_to = "VI", values_to = "observed") |>
    filter(is.finite(observed))
  C_rate <- C |> filter(setting %in% RATE_SETTINGS, status == "fitted")
  residuals_df <- C_rate |>
    inner_join(O, by = c("id", "year", "VI"), relationship = "many-to-many") |>
    mutate(
      fitted   = mn + (mx - mn) * (1 / (1 + exp(-rsp * (DOY - sos))) + 1 / (1 + exp(rau * (DOY - eos))) - 1),
      residual = observed - fitted
    )
  residual_summary <- residuals_df |>
    group_by(year, date, DOY, VI, setting) |>
    summarise(
      n               = n_distinct(id),
      median_residual = med(residual),
      Q25             = quantile(residual, 0.25, na.rm = TRUE),
      Q75             = quantile(residual, 0.75, na.rm = TRUE),
      .groups = "drop"
    )
  write_table(residual_summary, "08_residual_summary")
  p <- ggplot(residual_summary, aes(DOY, median_residual)) +
    geom_hline(yintercept = 0, linetype = 2) +
    geom_ribbon(aes(ymin = Q25, ymax = Q75), fill = "grey80") +
    geom_line() + geom_point(aes(size = n)) +
    facet_grid(VI + setting ~ year) +
    theme_bw() + labs(y = "Observed minus fitted VI", size = tools::toTitleCase(unit_label))
  save_plot(p, "08_seasonal_residuals")

  # 10. Rate-bound sensitivity (Default, Moderate, Relaxed on M2/M4/M6)
  rate_diff_summary <- NULL
  if (RUN_RATE_TEST) {
    t10 <- proc.time()
    rate_list <- mclapply(seq_len(nrow(C_rate)), function(i) {
      id0 <- C_rate$id[i]; yr0 <- C_rate$year[i]; vi0 <- C_rate$VI[i]; st0 <- C_rate$setting[i]
      cf  <- setNames(as.numeric(C_rate[i, PN]), PN)
      o   <- get_obs_fast(id0, yr0, vi0, st_map[[st0]])
      t_o <- o$t; y_o <- o$y
      tout <- seq(1, year_days(yr0), by = 0.1)
      b   <- get_bounds(t_o, y_o)
      lo0 <- b$lower; hi0 <- b$upper
      rss <- function(p) {
        v <- phenofit::doubleLog.Beck(p, t_o)
        if (any(!is.finite(v))) return(1e10)
        sum((y_o - v)^2)
      }
      original_rss <- rss(cf)

      map_dfr(c("Default", "Moderate", "Relaxed"), function(mode) {
        lo <- lo0; hi <- hi0
        if (mode != "Default") {
          lo[c("rsp", "rau")] <- pmin(lo[c("rsp", "rau")], if (mode == "Moderate") 0.03 else 0.015)
          hi[c("rsp", "rau")] <- pmax(hi[c("rsp", "rau")], if (mode == "Moderate") 0.5  else 1.0)
        }
        starts <- rbind(cf, b$prior)
        fits <- map(seq_len(nrow(starts)), function(j) {
          tryCatch(
            nlminb(pmax(lo, pmin(hi, starts[j, ])), rss, lower = lo, upper = hi,
                   control = list(iter.max = 1000, eval.max = 2000)),
            error = function(e) NULL
          )
        })
        fits <- keep(fits, ~ !is.null(.x) && .x$convergence == 0 && is.finite(.x$objective))
        base <- tibble(id = id0, year = yr0, VI = vi0, setting = st0, bound_setting = mode, original_RSS = original_rss)
        if (!length(fits)) return(mutate(base, status = "failed"))
        f   <- fits[[which.min(map_dbl(fits, "objective"))]]
        par <- setNames(f$par, PN)
        bind_cols(
          mutate(base, status = "fitted", RSS = f$objective, RMSE = sqrt(f$objective / length(y_o))),
          as_tibble_row(as.list(par)),
          get_phenology(tout, phenofit::doubleLog.Beck(par, tout))
        )
      })
    }, mc.cores = N_CORES)
    rate_sensitivity <- bind_rows(rate_list)
    write_table(rate_sensitivity, "09_rate_sensitivity")
    saveRDS(rate_sensitivity, file.path(out_dir, "09_rate_sensitivity.rds"))

    check <- rate_sensitivity |>
      filter(bound_setting == "Default") |>
      mutate(default_matches = status == "fitted" & abs(RSS - original_RSS) <= 1e-6 + 1e-3 * abs(original_RSS)) |>
      select(all_of(keys), default_matches)
    write_table(check, "09_default_refit_check")

    RL <- rate_sensitivity |>
      left_join(check, by = keys) |>
      pivot_longer(all_of(METRICS), names_to = "metric", values_to = "estimate")
    rr <- RL |> filter(bound_setting == "Default") |> select(all_of(keys), metric, reference = estimate)
    RD <- RL |>
      filter(bound_setting != "Default") |>
      left_join(rr, by = c(keys, "metric")) |>
      mutate(difference = if_else(default_matches & status == "fitted", estimate - reference, NA_real_))
    rate_diff_summary <- RD |>
      group_by(setting, VI, year, bound_setting, metric) |>
      summarise(
        n_pairs               = sum(is.finite(difference)),
        median_abs_difference = med(abs(difference)),
        Q90                   = q90(abs(difference)),
        .groups = "drop"
      )
    write_table(rate_diff_summary, "09_rate_difference_summary")
    p <- RD |>
      filter(metric %in% METRICS[1:3]) |>
      ggplot(aes(setting, difference, fill = bound_setting)) +
      geom_hline(yintercept = 0, linetype = 2) +
      geom_boxplot(outlier.size = 0.5) +
      facet_grid(VI + metric ~ year) +
      theme_bw() + labs(y = "Difference from default bounds (days)")
    save_plot(p, "09_rate_sensitivity")
    cat(sprintf("[Step 10] Rate-bound sensitivity done in %.1f s (default_matches: %.2f%%)\n",
                (proc.time() - t10)[3], 100 * mean(check$default_matches, na.rm = TRUE)))
  }

  # 11. Integrated assessment
  co <- consensus |>
    filter(metric %in% EVENTS[1:2]) |>
    group_by(setting, VI, metric) |>
    summarise(value = med(disagreement), .groups = "drop") |>
    pivot_wider(names_from = metric, values_from = value, names_prefix = "disagreement_")
  cv <- event_coverage |>
    filter(metric %in% EVENTS[1:2]) |>
    group_by(setting, VI, metric) |>
    summarise(value = pct(coverage %in% c("Limited", "Very limited", "Extrapolated", "Undefined")), .groups = "drop") |>
    pivot_wider(names_from = metric, values_from = value, names_prefix = "limited_")
  bd <- C |>
    group_by(setting, VI) |>
    summarise(pct_ratio6 = pct(abs(rate_ratio - 6) < TOL), .groups = "drop")
  model_assessment <- J |>
    group_by(setting, VI) |>
    summarise(
      n_models           = n(),
      pct_fitted         = pct(!is.na(status) & status == "fitted"),
      median_n           = med(n),
      median_R2          = med(R2),
      median_common_RMSE = med(common_RMSE),
      .groups = "drop"
    ) |>
    left_join(bd, by = c("setting", "VI")) |>
    left_join(co, by = c("setting", "VI")) |>
    left_join(cv, by = c("setting", "VI"))

  write_table(model_assessment, "10_model_assessment")
  write_table(SETTINGS, "00_settings")
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

  cat(sprintf("Finished %s in %.1f s.\n", out_dir, (proc.time() - t_start)[3]))
  print(model_assessment, n = Inf, width = Inf)

  invisible(list(
    model_assessment  = model_assessment,
    fit_summary       = fit_summary,
    phen_sensitivity  = phen_sensitivity,
    stability_summary = stability_summary,
    regional          = regional,
    rate_diff_summary = rate_diff_summary
  ))
}

# ------------------------------------------------------------------------------
# 3. Run 120 m grid sensitivity analysis
# ------------------------------------------------------------------------------
grid_sf <- st_read("data/input/Upo_wetland_grid.gpkg", quiet = TRUE) |>
  select(id)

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

res_120m <- run_sensitivity_pipeline(
  df_pheno      = df_grid,
  geom_sf       = grid_sf,
  eastern_ids   = EASTERN_GRIDS,
  out_dir       = "Results/sensitivity_analysis_120m",
  unit_label    = "grids",
  eastern_label = "Eastern grids",
  other_label   = "Other grids"
)

# Optional legacy reference check against Results/sensitivity_analysis/10_model_assessment.csv (if present)
ref_ma_path <- "Results/sensitivity_analysis/10_model_assessment.csv"
if (file.exists(ref_ma_path)) {
  ref_ma <- read.csv(ref_ma_path, stringsAsFactors = FALSE) |> arrange(setting, VI)
  new_ma <- res_120m$model_assessment |> arrange(setting, VI)
  num_cols <- setdiff(names(ref_ma), c("setting", "VI"))
  diffs <- vapply(num_cols, function(col) {
    max(abs(new_ma[[col]] - ref_ma[[col]]), na.rm = TRUE)
  }, numeric(1L))
  cat("\n--- Verification: sensitivity_analysis_120m vs sensitivity_analysis ---\n")
  print(diffs)
}

# ------------------------------------------------------------------------------
# 4. Run 30 m pixel sensitivity analysis
# ------------------------------------------------------------------------------
px_sf <- st_read(resolve_extracted("Upo_wetland_pixels_30m.gpkg"), quiet = TRUE) |>
  rename(id = pixel_id)

eastern_pixel_ids <- px_sf |>
  st_drop_geometry() |>
  filter(grid_id %in% EASTERN_GRIDS) |>
  pull(id)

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

res_30m <- run_sensitivity_pipeline(
  df_pheno      = df_pixel,
  geom_sf       = px_sf |> select(id),
  eastern_ids   = eastern_pixel_ids,
  out_dir       = "Results/sensitivity_analysis_30m",
  unit_label    = "pixels",
  eastern_label = "Eastern pixels",
  other_label   = "Other pixels"
)

# ------------------------------------------------------------------------------
# 5. Cross-scale comparison outputs (30 m pixel vs. 120 m grid)
# ------------------------------------------------------------------------------
COMP_DIR <- "Results/sensitivity_analysis_comparison"
dir.create(COMP_DIR, showWarnings = FALSE, recursive = TRUE)

ma_comp <- bind_rows(
  res_120m$model_assessment |> mutate(scale = "120m_grid"),
  res_30m$model_assessment  |> mutate(scale = "30m_pixel")
) |>
  select(scale, everything())
write.csv(ma_comp, file.path(COMP_DIR, "01_scale_model_assessment_comparison.csv"), row.names = FALSE)

stab_comp <- bind_rows(
  res_120m$stability_summary |> mutate(scale = "120m_grid"),
  res_30m$stability_summary  |> mutate(scale = "30m_pixel")
) |>
  select(scale, everything())
write.csv(stab_comp, file.path(COMP_DIR, "02_scale_stability_comparison.csv"), row.names = FALSE)

pair_comp <- bind_rows(
  res_120m$phen_sensitivity |> mutate(scale = "120m_grid"),
  res_30m$phen_sensitivity  |> mutate(scale = "30m_pixel")
) |>
  select(scale, everything())
write.csv(pair_comp, file.path(COMP_DIR, "03_scale_paired_sensitivity_comparison.csv"), row.names = FALSE)

reg_comp <- bind_rows(
  res_120m$regional |> mutate(scale = "120m_grid", sector = if_else(grepl("^Eastern", region), "Eastern", "Other")),
  res_30m$regional  |> mutate(scale = "30m_pixel", sector = if_else(grepl("^Eastern", region), "Eastern", "Other"))
) |>
  select(scale, sector, region, everything())
write.csv(reg_comp, file.path(COMP_DIR, "04_scale_regional_comparison.csv"), row.names = FALSE)

if (!is.null(res_120m$rate_diff_summary) && !is.null(res_30m$rate_diff_summary)) {
  rate_comp <- bind_rows(
    res_120m$rate_diff_summary |> mutate(scale = "120m_grid"),
    res_30m$rate_diff_summary  |> mutate(scale = "30m_pixel")
  ) |>
    select(scale, everything())
  write.csv(rate_comp, file.path(COMP_DIR, "05_scale_rate_sensitivity_comparison.csv"), row.names = FALSE)
}

# Multi-panel overview figure comparing 30 m pixel vs. 120 m grid across M1–M7
plot_df <- ma_comp |>
  select(scale, setting, VI, median_R2, median_common_RMSE, pct_ratio6, disagreement_SOS20, disagreement_EOS20) |>
  pivot_longer(
    cols = c(median_R2, median_common_RMSE, pct_ratio6, disagreement_SOS20, disagreement_EOS20),
    names_to = "diagnostic", values_to = "value"
  ) |>
  mutate(
    diagnostic = factor(
      diagnostic,
      levels = c("median_R2", "median_common_RMSE", "pct_ratio6", "disagreement_SOS20", "disagreement_EOS20"),
      labels = c("Median R²", "Median common RMSE", "Rate ratio = 6 (%)", "SOS20 disagreement (days)", "EOS20 disagreement (days)")
    )
  )

p_comp <- ggplot(plot_df, aes(setting, value, color = scale, group = scale)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2) +
  facet_grid(diagnostic ~ VI, scales = "free_y") +
  theme_bw() +
  labs(
    title = "Beck Double-Logistic Phenology Sensitivity: 30 m Pixel vs. 120 m Grid (2022–2024)",
    x = "Preprocessing setting", y = NULL, color = "Spatial scale"
  )
ggsave(file.path(COMP_DIR, "06_scale_comparison_overview.png"), p_comp, width = 10, height = 11, dpi = 300, bg = "white")

cat("\nCross-scale comparison written to:", normalizePath(COMP_DIR), "\n")
