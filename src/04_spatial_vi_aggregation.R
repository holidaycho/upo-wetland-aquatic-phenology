# Reproducible random streams and locale for this standalone script.
RNGkind("L'Ecuyer-CMRG")
set.seed(42)
invisible(Sys.setlocale("LC_TIME", "C"))

# ==============================================================================
# 04_spatial_vi_aggregation.R
#
# Purpose:
#   Evaluate 120 m grid-mean vs. grid-median optical aggregation sensitivity,
#   test OLS residuals with Cliff–Ord Moran's I, and fit exact maximum-likelihood
#   (ML) queen-contiguity spatial error models (SEMs) across all complete dates,
#   all 16 July–August dates, and Table 2 dates for all grids (n = 39–40) and
#   interior grids (n = 34; Manuscript Sections 2.5 & 3.4, Table 2, Table S2,
#   Figures S3–S5).
#   Helper functions above the main-analysis marker are also sourced by
#   src/07_ndvi_threshold_sem.R, src/08_zou_open_water_sem.R, and
#   src/09_zou_additional_analyses.R.
#
# Inputs (read-only; prefers Results/extracted_data/ from script 01, falling back to data/input/):
#   - VI_LST_pixel_30m.csv
#   - VI_LST_grid_120m.csv
#
# Outputs (Results/spatial_vi_aggregation/):
#   - grid_vi_distributions.csv
#   - table2_pixel_vi.csv
#   - mean_median_spatial_models.csv
#   - table2_mean_median_models.csv
#   - summer_mean_median_models.csv
# ==============================================================================



moran_global_analytic <- function(x, W) {
  n <- length(x); z <- x - mean(x); m2 <- sum(z^2); S0 <- sum(W)
  I_obs <- (n / S0) * as.numeric(crossprod(z, W %*% z)) / m2
  EI <- -1 / (n - 1)
  S1 <- 0.5 * sum((W + t(W))^2)
  S2 <- sum((rowSums(W) + colSums(W))^2)
  b2 <- n * sum(z^4) / (m2^2)
  var_I <- (n * ((n^2 - 3 * n + 3) * S1 - n * S2 + 3 * S0^2) -
              b2 * ((n^2 - n) * S1 - 2 * n * S2 + 6 * S0^2)) /
           ((n - 1) * (n - 2) * (n - 3) * S0^2) - EI^2
  z_val <- (I_obs - EI) / sqrt(max(var_I, 0))
  data.frame(I = I_obs, z = z_val, p = 2 * pnorm(-abs(z_val)))
}

# Cliff-Ord moments for OLS residuals with a normal approximation for the p-value.
moran_ols_resid <- function(fit, W) {
  e <- resid(fit); X <- model.matrix(fit)
  n <- length(e); k <- ncol(X); df <- n - k
  rs <- rowSums(W)
  if (any(rs == 0)) {
    keep <- rs > 0
    e <- e[keep]; X <- X[keep, , drop = FALSE]; W <- W[keep, keep, drop = FALSE]
    n <- length(e); df <- n - k
  }
  W <- W / rowSums(W)
  S0 <- sum(W)
  Ws <- 0.5 * (W + t(W))
  I_obs <- (n / S0) * as.numeric(crossprod(e, W %*% e)) / as.numeric(crossprod(e))
  H <- X %*% solve(crossprod(X)) %*% t(X)
  M <- diag(n) - H
  MW <- M %*% Ws
  tr_MW  <- sum(diag(MW))
  tr_MW2 <- sum(MW * t(MW))
  EI    <- (n / S0) * (tr_MW / df)
  var_I <- (n / S0)^2 * ((2 * tr_MW2 + tr_MW^2) / (df * (df + 2))) - EI^2
  z_val <- (I_obs - EI) / sqrt(max(var_I, 0))
  data.frame(I = I_obs, EI = EI, z = z_val, p = 2 * pnorm(-abs(z_val)))
}

# Exact Maximum Likelihood Spatial Error Model (y = X b + u, u = lam W u + eps)
fit_sem_ml <- function(y, X, W) {
  n <- length(y); k <- ncol(X)
  W <- W / rowSums(W)
  ev <- Re(eigen(W, only.values = TRUE)$values)
  lam_lo <- 1 / min(ev) + 1e-4
  lam_hi <- 1 / max(ev) - 1e-4

  ll_fn <- function(lam) {
    B <- diag(n) - lam * W
    By <- B %*% y; BX <- B %*% X
    beta <- solve(crossprod(BX), crossprod(BX, By))
    s2 <- as.numeric(crossprod(By - BX %*% beta)) / n
    -0.5 * n * (log(2 * pi) + log(s2) + 1) + sum(log(1 - lam * ev))
  }

  gl <- seq(max(lam_lo, -0.99), min(lam_hi, 0.99), length.out = 100)
  bi <- which.max(vapply(gl, ll_fn, numeric(1)))
  opt <- optimize(ll_fn, c(gl[max(1, bi - 1)], gl[min(length(gl), bi + 1)]), maximum = TRUE, tol = 1e-9)

  lam_hat <- opt$maximum
  ll_sem  <- opt$objective
  ll_ols  <- ll_fn(0)

  B <- diag(n) - lam_hat * W
  By <- B %*% y; BX <- B %*% X
  XtXi <- solve(crossprod(BX))
  beta <- as.numeric(XtXi %*% crossprod(BX, By))
  eps  <- as.numeric(By - BX %*% beta)
  s2   <- sum(eps^2) / n
  se   <- sqrt(diag(s2 * XtXi))
  z    <- beta / se
  p    <- 2 * pnorm(-abs(z))
  names(beta) <- names(se) <- names(z) <- names(p) <- colnames(X)

  lr_stat <- 2 * (ll_sem - ll_ols)
  lr_p    <- pchisq(lr_stat, df = 1, lower.tail = FALSE)
  aic_ols <- -2 * ll_ols + 2 * (k + 1)
  aic_sem <- -2 * ll_sem + 2 * (k + 2)
  mi_eps  <- moran_global_analytic(eps, W)

  list(
    beta = beta, se = se, z = z, p = p,
    lambda = lam_hat, ll_ols = ll_ols, ll_sem = ll_sem,
    lr_stat = lr_stat, lr_p = lr_p,
    aic_ols = aic_ols, aic_sem = aic_sem, delta_aic = aic_sem - aic_ols,
    eps_I = mi_eps$I, eps_p = mi_eps$p
  )
}


# --- Main analysis (run from project root) ---
# Rscript src/04_spatial_vi_aggregation.R [project_root]
# Compare grid-mean and grid-median optical summaries under OLS and queen-contiguity ML SEM.
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[1] else ".", mustWork = TRUE)
out <- file.path(root, "Results/spatial_vi_aggregation")
read_input <- function(path) read.csv(file.path(root, path))
resolve_extracted <- function(name) {
  p <- file.path("Results/extracted_data", name)
  if (file.exists(file.path(root, p))) p else file.path("data/input", name)
}

east <- c(28L, 34L, 39L, 43L, 47L, 48L)
table2_dates <- c("2022-07-25", "2022-08-25", "2023-07-27", "2023-08-12",
                  "2024-07-30", "2024-08-14")

pixels <- read_input(resolve_extracted("VI_LST_pixel_30m.csv"))
pixels <- subset(pixels, year %in% 2022:2024)
grid <- read_input(resolve_extracted("VI_LST_grid_120m.csv"))
grid <- subset(grid, year %in% 2022:2024)

# For the regular 4-by-4 layout, grid centres are means of the pixel centres.
layout <- unique(pixels[c("pixel_id", "grid_id", "x", "y")])
stopifnot(!anyDuplicated(layout$pixel_id), !anyDuplicated(layout[c("x", "y")]),
          all(table(layout$grid_id) == 16L), length(unique(layout$grid_id)) == 40L,
          !anyDuplicated(pixels[c("date", "pixel_id")]), !anyDuplicated(grid[c("date", "id")]),
          all(vapply(split(layout, layout$grid_id), function(cell) {
                isTRUE(all.equal(diff(sort(unique(cell$x))), rep(30, 3L)))
          }, logical(1))))
stopifnot(all(vapply(split(layout, layout$grid_id), function(cell) {
  isTRUE(all.equal(diff(sort(unique(cell$y))), rep(30, 3L)))
}, logical(1))))
centres <- aggregate(cbind(x, y) ~ grid_id, layout, mean)
dx <- abs(outer(centres$x, centres$x, "-"))
dy <- abs(outer(centres$y, centres$y, "-"))
queen <- 1 * (dx <= 120 & dy <= 120 & (dx + dy > 0))
dimnames(queen) <- list(centres$grid_id, centres$grid_id)

# Select all complete 40-grid dates (16/16 valid NDVI, EVI, and LST) plus Table 2 dates (including 2024-07-30, n = 39).
complete <- aggregate(cbind(full = as.integer(grid$n_lst == 16L &
                         grid$n_evi == 16L & grid$n_ndvi == 16L)) ~ date, grid, sum)
full_dates <- complete$date[complete$full == 40L]
summer_dates <- sort(unique(c(full_dates[substr(full_dates, 6, 7) %in% c("07", "08")],
                             table2_dates)))
dates <- sort(unique(c(full_dates, table2_dates)))
pixels <- subset(pixels, date %in% dates)
groups <- split(pixels, interaction(pixels$date, pixels$grid_id, drop = TRUE))

summarize_vi <- function(vi) {
  field <- tolower(vi)
  flag <- paste0("n_", field)
  matched <- subset(grid, date %in% dates & n_lst == 16L & is.finite(kelvin))
  matched <- matched[matched[[flag]] == 16L & is.finite(matched[[field]]), ]
  distributions <- do.call(rbind, lapply(groups, function(cell) {
    v <- cell[[field]] / 10000
    if (length(v) != 16L || any(!is.finite(v))) return(NULL)
    data.frame(date = cell$date[1], id = cell$grid_id[1], pixel_id = cell$pixel_id,
               VI = vi, value = v)
  }))
  dist <- merge(distributions, matched[c("date", "id")], by = c("date", "id"))
  cells <- split(dist, interaction(dist$date, dist$id, drop = TRUE))
  summary <- do.call(rbind, lapply(cells, function(cell) {
    v <- cell$value
    data.frame(date = cell$date[1], id = cell$id[1], VI = vi,
               pixel_mean = mean(v), pixel_median = median(v),
               q25 = unname(quantile(v, 0.25)), q75 = unname(quantile(v, 0.75)),
               minimum = min(v), maximum = max(v))
  }))
  matched$stored_mean <- matched[[field]] / 10000
  matched$LST_C <- matched$kelvin - 273.15
  summary <- merge(summary, matched[c("date", "id", "stored_mean", "LST_C")],
                   by = c("date", "id"))
  stopifnot(nrow(summary) == nrow(matched),
            max(abs(summary$pixel_mean - summary$stored_mean)) < 1e-8)
  summary$mean_minus_median <- summary$pixel_mean - summary$pixel_median
  summary$eastern <- summary$id %in% east
  list(summary = summary, pixels = subset(dist, date %in% table2_dates))
}

fit_models <- function(cell, response, subset_name) {
  weights <- queen[as.character(cell$id), as.character(cell$id), drop = FALSE]
  if (any(rowSums(weights) == 0)) {
    stop("Queen neighborhood contains an isolated grid for ", cell$date[1])
  }
  y <- cell[[response]]
  x <- cell$LST_C
  ols <- lm(y ~ x)
  moran <- moran_ols_resid(ols, weights)
  sem <- fit_sem_ml(y, cbind(Intercept = 1, LST = x), weights)
  ols_coef <- coef(summary(ols))[2, ]
  data.frame(date = cell$date[1], VI = cell$VI[1], sample = subset_name,
             summary = response, n = nrow(cell), pearson_r = cor(x, y),
             ols_slope = ols_coef[1], ols_se = ols_coef[2], ols_p = ols_coef[4],
             ols_adj_r2 = summary(ols)$adj.r.squared,
             ols_moran_i = moran$I, ols_moran_p = moran$p,
             sem_slope = unname(sem$beta["LST"]), sem_se = unname(sem$se["LST"]),
             sem_p = unname(sem$p["LST"]), sem_lambda = sem$lambda,
             sem_aic_difference = sem$delta_aic, sem_lr_p = sem$lr_p,
             sem_moran_i = sem$eps_I, sem_moran_p = sem$eps_p)
}

vi_data <- lapply(c("NDVI", "EVI"), summarize_vi)
grid_vi <- do.call(rbind, lapply(vi_data, "[[", "summary"))
table2_pixels <- do.call(rbind, lapply(vi_data, "[[", "pixels"))
result <- do.call(rbind, lapply(split(grid_vi, interaction(grid_vi$date, grid_vi$VI, drop = TRUE)),
                              function(cell) {
  interior <- subset(cell, !eastern)
  rbind(fit_models(cell, "pixel_mean", "all"),
        fit_models(cell, "pixel_median", "all"),
        fit_models(interior, "pixel_mean", "interior"),
        fit_models(interior, "pixel_median", "interior"))
}))
result <- result[order(result$date, result$VI, result$sample, result$summary), ]
result$complete <- result$date %in% full_dates
result$table2 <- result$date %in% table2_dates
result$july_august <- result$date %in% summer_dates

dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(grid_vi, file.path(out, "grid_vi_distributions.csv"), row.names = FALSE)
write.csv(table2_pixels, file.path(out, "table2_pixel_vi.csv"), row.names = FALSE)
write.csv(result, file.path(out, "mean_median_spatial_models.csv"), row.names = FALSE)
write.csv(subset(result, table2), file.path(out, "table2_mean_median_models.csv"), row.names = FALSE)
write.csv(subset(result, july_august), file.path(out, "summer_mean_median_models.csv"), row.names = FALSE)
cat("Wrote matched optical summaries and queen-contiguity models to", normalizePath(out), "\n")
