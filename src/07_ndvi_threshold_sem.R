# Reproducible random streams and locale for this standalone script.
RNGkind("L'Ecuyer-CMRG")
set.seed(42)
invisible(Sys.setlocale("LC_TIME", "C"))

# ==============================================================================
# 07_ndvi_threshold_sem.R
#
# Purpose:
#   Evaluate the date-specific within-grid NDVI < -0.20 pixel-fraction SEM
#   sensitivity analysis across all 16 July–August dates and Table 2 dates
#   (all available grids and interior 34 grids; Manuscript Sections 2.5 & 3.4).
#   The helper function fit_pair() defined below is also imported by
#   src/08_zou_open_water_sem.R.
#
# Usage:
#   Rscript src/07_ndvi_threshold_sem.R [project_root] [output_dir]
#   (Also honors optional UPO_ROOT, UPO_OUTPUT, and UPO_SPATIAL_INPUT env vars.)
#
# Inputs (read-only):
#   - VI_LST_pixel_30m.csv (prefers Results/extracted_data/, fallback data/input/)
#   - Results/spatial_vi_aggregation/grid_vi_distributions.csv
#   - Results/spatial_vi_aggregation/summer_mean_median_models.csv
#
# Outputs (Results/ndvi_threshold_sem/ by default):
#   - 01_ndvi_threshold_grid_date.csv
#   - 02_sem_comparison_16_dates.csv
#   - 03_sem_comparison_table2_dates.csv
#   - sessionInfo.txt
# ==============================================================================
args <- commandArgs(trailingOnly = TRUE)
root <- if (nzchar(Sys.getenv("UPO_ROOT"))) {
  Sys.getenv("UPO_ROOT")
} else if (length(args) >= 1L && nzchar(args[1])) {
  args[1]
} else {
  "."
}
root <- normalizePath(root, mustWork = TRUE)
out <- if (nzchar(Sys.getenv("UPO_OUTPUT"))) {
  Sys.getenv("UPO_OUTPUT")
} else if (length(args) >= 2L && nzchar(args[2])) {
  args[2]
} else {
  file.path(root, "Results/ndvi_threshold_sem")
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Reuse the exact SEM and Moran functions from 04_spatial_vi_aggregation.R.
source_text <- readLines(file.path(root, "src", "04_spatial_vi_aggregation.R"),
                         encoding = "UTF-8", warn = FALSE)
end <- grep("# --- Main analysis (run from project root) ---", source_text, fixed = TRUE)
stopifnot(length(end) == 1L)
eval(parse(text = source_text[seq_len(end - 1L)]))

read_project <- function(path) read.csv(file.path(root, path), stringsAsFactors = FALSE)
px_path <- if (file.exists(file.path(root, "Results/extracted_data/VI_LST_pixel_30m.csv"))) {
  "Results/extracted_data/VI_LST_pixel_30m.csv"
} else {
  "data/input/VI_LST_pixel_30m.csv"
}
px <- read_project(px_path)
spatial_input <- Sys.getenv("UPO_SPATIAL_INPUT", "Results/spatial_vi_aggregation")
grid_vi <- read_project(file.path(spatial_input, "grid_vi_distributions.csv"))
summer <- read_project(file.path(spatial_input, "summer_mean_median_models.csv"))
dates <- sort(unique(summer$date))
stopifnot(length(dates) == 16L, !anyDuplicated(px[c("date", "pixel_id")]))
table2_dates <- c("2022-07-25", "2022-08-25", "2023-07-27",
                  "2023-08-12", "2024-07-30", "2024-08-14")
east <- c(28L, 34L, 39L, 43L, 47L, 48L)

layout <- unique(px[c("pixel_id", "grid_id", "x", "y")])
stopifnot(!anyDuplicated(layout$pixel_id), all(table(layout$grid_id) == 16L))
centres <- aggregate(cbind(x, y) ~ grid_id, layout, mean)
dx <- abs(outer(centres$x, centres$x, "-"))
dy <- abs(outer(centres$y, centres$y, "-"))
queen <- 1 * (dx <= 120 & dy <= 120 & (dx + dy > 0))
dimnames(queen) <- list(centres$grid_id, centres$grid_id)

px <- px[px$date %in% dates, ]
cells <- split(px, interaction(px$date, px$grid_id, drop = TRUE))
fractions <- do.call(rbind, lapply(cells, function(cell) {
  n_valid <- sum(is.finite(cell$ndvi))
  if (nrow(cell) != 16L || n_valid != 16L) return(NULL)
  n_open <- sum(cell$ndvi / 10000 < -0.2)
  data.frame(date = cell$date[1], id = cell$grid_id[1], n_valid = n_valid,
             n_below = n_open, fraction = n_open / 16)
}))
write.csv(fractions, file.path(out, "01_ndvi_threshold_grid_date.csv"), row.names = FALSE)
sub <- merge(grid_vi[grid_vi$date %in% dates, ], fractions, by = c("date", "id"))
stopifnot(!anyDuplicated(sub[c("date", "id", "VI")]))

fit_pair <- function(cell, response, sample_name) {
  cell <- cell[order(cell$id), ]
  W <- queen[as.character(cell$id), as.character(cell$id), drop = FALSE]
  if (any(rowSums(W) == 0)) stop("Isolated grid in ", cell$date[1])
  y <- cell[[response]]
  X0 <- cbind(Intercept = 1, LST = cell$LST_C)
  X1 <- cbind(X0, OWF = cell$fraction)
  base <- fit_sem_ml(y, X0, W)
  row <- data.frame(date = cell$date[1], VI = cell$VI[1], sample = sample_name,
                    vi_summary = response, n = nrow(cell),
                    n_grids_below = sum(cell$fraction > 0),
                    n_pixels_below = sum(cell$n_below),
                    owf_min = min(cell$fraction), owf_max = max(cell$fraction),
                    cor_lst_owf = if (sd(cell$fraction) > 0) cor(cell$LST_C, cell$fraction) else NA_real_,
                    baseline_slope = unname(base$beta["LST"]), baseline_se = unname(base$se["LST"]),
                    baseline_p = unname(base$p["LST"]), baseline_lambda = base$lambda,
                    adjusted_slope = NA_real_, adjusted_se = NA_real_, adjusted_p = NA_real_,
                    adjusted_owf_slope = NA_real_, adjusted_owf_p = NA_real_,
                    adjusted_lambda = NA_real_, adjusted_resid_moran_p = NA_real_,
                    adjusted_aic = NA_real_, baseline_aic = base$aic_sem,
                    vif_lst = NA_real_, status = "ok")
  if (sd(cell$fraction) == 0 || qr(X1)$rank < ncol(X1)) {
    row$status <- "not estimable: constant or collinear fraction"
    return(row)
  }
  result <- tryCatch(fit_sem_ml(y, X1, W), error = function(e) e)
  if (inherits(result, "error")) {
    row$status <- paste("model error:", conditionMessage(result))
    return(row)
  }
  row$adjusted_slope <- unname(result$beta["LST"])
  row$adjusted_se <- unname(result$se["LST"])
  row$adjusted_p <- unname(result$p["LST"])
  row$adjusted_owf_slope <- unname(result$beta["OWF"])
  row$adjusted_owf_p <- unname(result$p["OWF"])
  row$adjusted_lambda <- result$lambda
  row$adjusted_resid_moran_p <- result$eps_p
  row$adjusted_aic <- result$aic_sem
  row$vif_lst <- 1 / (1 - cor(cell$LST_C, cell$fraction)^2)
  row
}

groups <- split(sub, interaction(sub$date, sub$VI, drop = TRUE))
models <- do.call(rbind, lapply(groups, function(cell) {
  do.call(rbind, lapply(c("all", "interior"), function(sample_name) {
    sample <- if (sample_name == "all") cell else cell[!(cell$id %in% east), ]
    do.call(rbind, lapply(c("pixel_mean", "pixel_median"),
                          function(response) fit_pair(sample, response, sample_name)))
  }))
}))
models$table2 <- models$date %in% table2_dates
models <- models[order(models$date, models$VI, models$sample, models$vi_summary), ]
write.csv(models, file.path(out, "02_sem_comparison_16_dates.csv"), row.names = FALSE, na = "")
write.csv(models[models$table2, ], file.path(out, "03_sem_comparison_table2_dates.csv"),
          row.names = FALSE, na = "")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
print(table(models$status))
print(models[models$table2 & models$sample == "all" & models$vi_summary == "pixel_mean",
             c("date", "VI", "n", "n_grids_below", "baseline_slope", "baseline_p",
               "adjusted_slope", "adjusted_p", "status")], row.names = FALSE)
