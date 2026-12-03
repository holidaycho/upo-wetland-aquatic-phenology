# ==============================================================================
# 11_generate_tables.R
#
# Purpose:
#   Generate the manuscript and supplemental tables from the result files
#   written by scripts 01–09:
#     - Tables 1–5 and Table S1 as Word files (US Letter, portrait, 2.5 cm margins,
#       Times New Roman; one table per file, as PeerJ requires)
#     - Table S2 as an Excel workbook (768 model rows in two sheets)
#   Output: Results/manuscript_tables/
#
# Usage:
#   Rscript src/11_generate_tables.R [project_root] [out_dir]
#
# Packages: officer, flextable, openxlsx
# ==============================================================================
suppressPackageStartupMessages({
  library(officer)
  library(flextable)
  library(openxlsx)
})
invisible(Sys.setlocale("LC_TIME", "C"))
# Symbols such as \u2013 and \u2212 need a UTF-8 session (the default on R >= 4.2 for Windows).
if (!isTRUE(l10n_info()[["UTF-8"]])) {
  for (loc in c("C.UTF-8", "en_US.UTF-8", "English_United States.utf8")) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
  }
}

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[1] else ".", mustWork = TRUE)
OUT_DIR <- if (length(args) >= 2L && nzchar(args[2])) args[2] else file.path(root, "Results/manuscript_tables")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
res <- function(...) {
  f <- file.path(root, "Results", ...)
  if (!file.exists(f)) stop("Missing result file: ", f)
  read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
}

# ------------------------------------------------------------------------------
# Formatting helpers
# ------------------------------------------------------------------------------
MINUS <- "−"
FONT <- "Times New Roman"
TABLE_PT <- 9
NOTE_PT <- 10

num <- function(x, d) {
  out <- formatC(x, format = "f", digits = d, big.mark = ",")
  out <- sub("^-", MINUS, out)
  out[is.na(x)] <- "—"
  out
}
signed <- function(x, d) {
  # Keep four decimals when three would print as 0.000.
  d <- ifelse(abs(x) < 0.5 * 10^-d, d + 1L, d)
  vapply(seq_along(x), function(i) {
    s <- formatC(abs(x[i]), format = "f", digits = d[i])
    paste0(if (x[i] < 0) MINUS else "+", s)
  }, character(1))
}
stars <- function(p) {
  ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", " NS")))
}
fval <- function(x) ifelse(x < 10, formatC(x, format = "f", digits = 2), formatC(x, format = "f", digits = 1))
pct <- function(x) ifelse(abs(x - 100) < 1e-9, "100", num(x, 1))
twips <- function(w) w / 1440   # column widths below are in twips (1 inch = 1440)

txt <- function(x, italic = FALSE, sup = FALSE, bold = FALSE, size = NOTE_PT) {
  ftext(x, fp_text(font.family = FONT, font.size = size, italic = italic, bold = bold,
                   vertical.align = if (sup) "superscript" else "baseline"))
}

base_table <- function(df, widths, center_cols) {
  ft <- flextable(df)
  ft <- font(ft, fontname = FONT, part = "all")
  ft <- fontsize(ft, size = TABLE_PT, part = "all")
  ft <- align(ft, align = "left", part = "all")
  if (length(center_cols)) ft <- align(ft, j = center_cols, align = "center", part = "all")
  ft <- valign(ft, valign = "bottom", part = "header")
  ft <- padding(ft, padding.top = 1.5, padding.bottom = 1.5, padding.left = 2, padding.right = 2, part = "all")
  ft <- line_spacing(ft, space = 1, part = "all")
  ft <- width(ft, width = twips(widths))
  ft <- height_all(ft, height = 0.1, part = "all")
  ft <- hrule(ft, rule = "atleast", part = "all")
  ft <- set_table_properties(ft, layout = "fixed")
  ft
}

# Header row: each element is a list of (text, italic, sup) pieces.
add_header <- function(ft, header) {
  for (j in seq_along(header)) {
    parts <- lapply(header[[j]], function(p) {
      p <- c(p, FALSE, FALSE)[1:3]
      if (isTRUE(as.logical(p[[3]]))) as_sup(p[[1]]) else if (isTRUE(as.logical(p[[2]]))) as_i(p[[1]]) else as_chunk(p[[1]])
    })
    ft <- compose(ft, i = 1, j = j, part = "header", value = do.call(as_paragraph, parts))
  }
  ft <- font(ft, fontname = FONT, part = "header")
  ft <- fontsize(ft, size = TABLE_PT, part = "header")
  ft <- bold(ft, bold = FALSE, part = "header")
  border_remove(ft) |>
    hline(i = 1, part = "header", border = fp_border(width = 0.75)) |>
    hline_bottom(part = "body", border = fp_border(width = 0.75))
}
H <- function(...) list(list(...))
h <- function(x) list(list(x))

write_table <- function(ft, number, title, notes, file) {
  doc <- read_docx()
  doc <- body_add_fpar(doc, fpar(txt(paste0("Table ", number, ". ", title), bold = TRUE, size = 12),
                                 fp_p = fp_par(padding.bottom = 6)))
  doc <- body_add_flextable(doc, ft, align = "left")
  doc <- body_add_fpar(doc, do.call(fpar, c(notes, list(fp_p = fp_par(padding.top = 6, line_spacing = 1.15)))))
  doc <- body_set_default_section(doc, prop_section(
    page_size = page_size(width = 8.5, height = 11, orient = "portrait"),
    page_margins = page_mar(top = 0.984, bottom = 0.984, left = 0.984, right = 0.984,
                                header = 0.492, footer = 0.492, gutter = 0)))
  print(doc, target = file.path(OUT_DIR, file))
  cat("Saved", file, "\n")
}

# ------------------------------------------------------------------------------
# Table 1: Landsat image coverage, 2022–2024
# ------------------------------------------------------------------------------
t1 <- res("weather_and_ancillary_analyses/01_table1_image_counts_by_year.csv")
t1 <- t1[order(t1$year), ]
d1 <- data.frame(
  Year = c(as.character(t1$year), "Total"),
  total = c(t1$total_L2SP_scenes, sum(t1$total_L2SP_scenes)),
  vi = c(t1$scenes_any_full16_ndvi, sum(t1$scenes_any_full16_ndvi)),
  lst = c(t1$scenes_any_full16_lst, sum(t1$scenes_any_full16_lst)),
  all40 = c(t1$scenes_all40_full16_vi_lst, sum(t1$scenes_all40_full16_vi_lst)),
  julaug = as.character(c(t1$scenes_jul_aug_all40, sum(t1$scenes_jul_aug_all40))),
  stringsAsFactors = FALSE)
ft1 <- base_table(d1, c(900, 1300, 1900, 1900, 1700, 1704), 2:6)
ft1 <- add_header(ft1, c(h("Year"), h("Total L2SP scenes"),
                         H(list("Scenes with ≥ 1 grid at 16/16 optical pixels")),
                         H(list("Scenes with ≥ 1 grid at 16/16 LST pixels")),
                         h("Complete 40-grid scenes (VI & LST at 16/16)"),
                         h("Complete July–August 40-grid scenes")))
for (i in which(d1$Year %in% c("2024", "Total"))) {
  ft1 <- compose(ft1, i = i, j = 6, value = as_paragraph(as_chunk(d1$julaug[i]), as_sup("a")))
}
write_table(ft1, 1, "Landsat image coverage during 2022–2024", list(
  txt("a", sup = TRUE),
  txt("On 30 July 2024, 39 of 40 grids met the 16/16 coverage criteria (Grid 48 had nine valid pixels); this date is included alongside the "),
  txt(sprintf("%d complete 40-grid July–August scenes (", sum(t1$scenes_jul_aug_all40))),
  txt("n", italic = TRUE),
  txt(sprintf(" = %d peak-season dates total) in the spatial regressions (Tables 3, 5, and S2).", sum(t1$scenes_jul_aug_all40) + 1L))
), "Table 1.docx")

# ------------------------------------------------------------------------------
# Table 2: Preprocessing settings M1–M7
# ------------------------------------------------------------------------------
t2 <- res("sensitivity_analysis_120m/00_settings.csv")
comparison <- c(M1 = "Narrower fitting window", M2 = "Reference", M3 = "Full-year fitting window",
                M4 = "Less restrictive cutoff, selected for primary analysis",
                M5 = "Further relaxation of cutoff", M6 = "Removal of cutoff",
                M7 = "Reference settings with two iterative fitting passes")
d2 <- data.frame(
  Setting = t2$setting,
  window = paste0(t2$doy_min, "–", t2$doy_max),
  cutoff = ifelse(is.finite(t2$threshold), paste0("NDVI > ", num(t2$threshold, 2)), "No minimum NDVI cutoff"),
  comp = unname(comparison[t2$setting]),
  stringsAsFactors = FALSE)
ft2 <- base_table(d2, c(900, 1600, 2300, 4560), integer(0))
ft2 <- add_header(ft2, c(h("Setting"), h("Day-of-year window"), h("NDVI cutoff"), h("Comparison with M2")))
ft2 <- bold(ft2, i = which(d2$Setting == "M4"), part = "body")
n_set <- nrow(t2)
write_table(ft2, 2, "Preprocessing settings compared for Beck double-logistic curve fitting", list(
  txt(paste0("Day-of-year limits are inclusive. All fits required at least 12 observations with finite NDVI and a finite modeled index. ",
             "M1–M6 used a single equal-weight pass. Each setting was applied at 120 m (",
             format(n_set * 2L * 3L * 40L, big.mark = ","), " fits in total) and 30 m (",
             format(n_set * 2L * 3L * 640L, big.mark = ","), " fits). Bold indicates the setting used for the primary analysis."))
), "Table 2.docx")

# ------------------------------------------------------------------------------
# Table 3: Baseline OLS and queen-SEM regressions of VI on LST (six dates)
# ------------------------------------------------------------------------------
t3 <- res("spatial_vi_aggregation/table2_mean_median_models.csv")
t3 <- t3[as.logical(t3$table2), ]
pick <- function(d, v, s, m) t3[t3$date == d & t3$VI == v & t3$sample == s & t3$summary == m, ][1, ]
keys <- expand.grid(VI = c("NDVI", "EVI"), date = sort(unique(t3$date)), stringsAsFactors = FALSE)[, c("date", "VI")]
d3 <- do.call(rbind, lapply(seq_len(nrow(keys)), function(k) {
  d <- keys$date[k]; v <- keys$VI[k]
  am <- pick(d, v, "all", "pixel_mean"); ad <- pick(d, v, "all", "pixel_median")
  im <- pick(d, v, "interior", "pixel_mean"); id <- pick(d, v, "interior", "pixel_median")
  data.frame(Date = d, VI = v, n = as.character(am$n),
             ols = paste0(num(am$ols_slope, 3), " (", num(am$ols_se, 3), ")"),
             r2 = num(am$ols_adj_r2, 3),
             moran = paste0(num(am$ols_moran_i, 3), stars(am$ols_moran_p)),
             full_mean = paste0(num(am$sem_slope, 3), stars(am$sem_p)),
             full_median = paste0(num(ad$sem_slope, 3), stars(ad$sem_p)),
             int_mean = paste0(num(im$sem_slope, 3), stars(im$sem_p)),
             int_median = paste0(num(id$sem_slope, 3), stars(id$sem_p)),
             stringsAsFactors = FALSE)
}))
ft3 <- base_table(d3, c(1100, 650, 450, 1300, 800, 950, 1000, 1050, 1050, 1054), 3:10)
ft3 <- add_header(ft3, c(h("Date"), h("VI"), H(list("n", TRUE)), h("Mean VI OLS slope (SE)"),
                         H(list("Mean VI OLS adj. "), list("R", TRUE), list("2", FALSE, TRUE)),
                         H(list("Mean VI OLS residual Moran’s "), list("I", TRUE)),
                         h("Full SEM, mean VI"), h("Full SEM, median VI"),
                         h("Interior SEM, mean VI"), h("Interior SEM, median VI")))
write_table(ft3, 3, "Baseline spatial regressions of vegetation indices on Landsat surface temperature at 120 m", list(
  txt("SEM columns report LST slope in VI units per °C using row-standardized queen contiguity. Significance: NS ("),
  txt("p", italic = TRUE), txt(" ≥ 0.05), * ("), txt("p", italic = TRUE), txt(" < 0.05), ** ("),
  txt("p", italic = TRUE), txt(" < 0.01), *** ("), txt("p", italic = TRUE),
  txt(paste0(" < 0.001). Slight differences in OLS values relative to the initial unscreened averages reflect uniform Collection 2 ",
             "QA_PIXEL/QA_RADSAT masking and strict 16/16 pixel completeness per grid. The interior sample excludes the six eastern grids (")),
  txt("n", italic = TRUE),
  txt(sprintf(" = %d). Supplemental Table S2 reports full diagnostics across all 16 July–August dates.",
              pick(keys$date[1], "NDVI", "interior", "pixel_mean")$n))
), "Table 3.docx")

# ------------------------------------------------------------------------------
# Table 4: Annual M4 phenology estimates and LMM tests of year
# ------------------------------------------------------------------------------
ph <- res("phenology_M4_comparison/01_scale_phenology_summary.csv")
fit <- res("phenology_M4_comparison/02_scale_fit_summary.csv")
yt <- res("phenology_no_fit_cutoff/phenology_year_tests.csv")
sp <- res("zou_additional_analyses/12_phenology_lmm_spatial_check.csv")
zs <- res("zou_additional_analyses/10_phenology_30m_zou_stratified_lmm.csv")
SCALE <- c("120m_grid" = "120 m grid", "30m_pixel" = "30 m pixel")
YT_SAMPLE <- c("120m_grid" = "120m_all", "30m_pixel" = "30m_all")
METRICS <- c("SOS20", "EOS20", "LGS20")
rows4 <- expand.grid(year = 2022:2024, VI = c("EVI", "NDVI"), scale = names(SCALE), stringsAsFactors = FALSE)
d4 <- do.call(rbind, lapply(seq_len(nrow(rows4)), function(k) {
  r <- rows4[k, ]
  p <- ph[ph$scale == r$scale & ph$VI == r$VI & ph$year == r$year, ]
  f <- fit[fit$scale == r$scale & fit$VI == r$VI & fit$year == r$year, ]
  metric <- METRICS[r$year - 2021L]
  y <- yt[yt$sample == YT_SAMPLE[[r$scale]] & yt$VI == r$VI & yt$metric == metric, ]
  mi <- function(m) paste0(num(round(p[[paste0(m, "_median")]]), 0), " (", num(p[[paste0(m, "_IQR")]], 1), ")")
  data.frame(Scale = SCALE[[r$scale]], VI = r$VI, Year = as.character(r$year),
             n = format(f$n_fitted, big.mark = ",", trim = TRUE), R2 = num(f$median_R2, 3), RMSE = num(f$median_RMSE, 4),
             SOS = mi("SOS20"), EOS = mi("EOS20"), LGS = mi("LGS20"),
             F = paste0(metric, ": ", fval(y$F), stars(y$p)),
             mark = if (r$scale == "120m_grid") "a" else if (r$VI == "EVI") "b" else "",
             stringsAsFactors = FALSE)
}))
marks4 <- d4$mark; d4$mark <- NULL
ft4 <- base_table(d4, c(1150, 650, 550, 500, 800, 800, 1000, 1000, 1000, 1954), 4:10)
for (i in which(nzchar(marks4))) ft4 <- compose(ft4, i = i, j = 10, value = as_paragraph(as_chunk(d4$F[i]), as_sup(marks4[i])))
ft4 <- add_header(ft4, c(h("Scale"), h("VI"), h("Year"), H(list("n", TRUE)),
                         H(list("Median "), list("R", TRUE), list("2", FALSE, TRUE)), h("Median RMSE"),
                         h("SOS20 Median (IQR)"), h("EOS20 Median (IQR)"), h("LGS20 Median (IQR)"),
                         H(list("LMM Year "), list("F", TRUE), list(" [SOS20 / EOS20 / LGS20]"))))
# Footnote values: paired within-grid queen SEMs (all 40 grids unless stated)
s40 <- function(v, m) sp[sp$sample == "120m_all_40" & sp$VI == v & sp$metric == m, ]
sint <- function(v, m) sp[sp$sample == "120m_interior_34" & sp$VI == v & sp$metric == m, ]
sd <- function(x) paste0(if (x < 0) MINUS else "+", formatC(abs(x), format = "f", digits = 1), " d")
st <- function(p) gsub(" ", "", stars(p))
veg <- zs[zs$stratum == "30m_veg_studyJJA_lt50" & zs$VI == "EVI", ]
vF <- function(m) fval(veg$F_val[veg$metric == m])
write_table(ft4, 4, "Annual phenological estimates (M4) and mixed-model tests of year", list(
  txt("Significance: NS ("), txt("p", italic = TRUE), txt(" ≥ 0.05), * ("), txt("p", italic = TRUE),
  txt(" < 0.05), ** ("), txt("p", italic = TRUE), txt(" < 0.01), *** ("), txt("p", italic = TRUE), txt(" < 0.001). "),
  txt("a", sup = TRUE),
  txt(sprintf(paste0("In paired within-grid queen SEMs accounting for residual spatial autocorrelation at 120 m, primary shifts remained significant ",
                     "(EVI SOS20 %s in 2023 [%s] and %s in 2024 [%s]; EVI EOS20 %s in 2023 [%s]; NDVI 2024 SOS20 %s, EOS20 %s, and LGS20 %s [all ***]), ",
                     "whereas EVI LGS20 (all pairwise contrasts NS, including interior 34 grids), 2024 vs. 2022 EVI EOS20 (NS), 2023 vs. 2022 NDVI EOS20 (NS), ",
                     "and 2023 vs. 2022 NDVI LGS20 across all 40 grids (NS; "),
              sd(s40("EVI", "SOS20")$sem_d23), st(s40("EVI", "SOS20")$sem_p23),
              sd(s40("EVI", "SOS20")$sem_d24), st(s40("EVI", "SOS20")$sem_p24),
              sd(s40("EVI", "EOS20")$sem_d23), st(s40("EVI", "EOS20")$sem_p23),
              sd(s40("NDVI", "SOS20")$sem_d24), sd(s40("NDVI", "EOS20")$sem_d24), sd(s40("NDVI", "LGS20")$sem_d24))),
  txt("p", italic = TRUE),
  txt(sprintf(" = %s within the interior 34 grids) were non-significant. ", formatC(sint("NDVI", "LGS20")$sem_p23, format = "f", digits = 3))),
  txt("b", sup = TRUE),
  txt("Restricting 30 m EVI LMMs to Zou vegetated pixels (2022–2024 JJA WBF < 0.50, "),
  txt("n", italic = TRUE), txt(sprintf(" = %s, median ", format(veg$n_obs[1], big.mark = ","))),
  txt("R", italic = TRUE), txt("2", sup = TRUE),
  txt(sprintf(" = %s) yielded consistent year effects (SOS20 ", num(veg$med_R2[1], 3))),
  txt("F", italic = TRUE), txt(sprintf(" = %s, EOS20 ", vF("SOS20"))),
  txt("F", italic = TRUE), txt(sprintf(" = %s, LGS20 ", vF("EOS20"))),
  txt("F", italic = TRUE), txt(sprintf(" = %s, all ***).", vF("LGS20")))
), "Table 4.docx")

# ------------------------------------------------------------------------------
# Table 5: Sensitivity of SEM LST slopes to open-water and MNDWI covariates
# ------------------------------------------------------------------------------
t5 <- res("zou_additional_analyses/04_sem_covariate_comparison_table2.csv")
t5 <- t5[t5$sample == "all" & t5$summary == "pixel_mean", ]
cnt <- res("zou_additional_analyses/05_sem_covariate_summary_counts.csv")
MODELS <- c("1_Baseline_SEM", "2_SameDate_Zou_OWF", "3_PreStudy_Zou_JJA_WBF", "4_SameDate_MNDWI_gt0", "5_SameDate_Mean_MNDWI")
keys5 <- expand.grid(VI = c("EVI", "NDVI"), date = sort(unique(t5$date)), stringsAsFactors = FALSE)[, c("date", "VI")]
cell5 <- function(d, v, m) t5[t5$date == d & t5$VI == v & t5$model == m, ][1, ]
d5 <- do.call(rbind, lapply(seq_len(nrow(keys5)), function(k) {
  vals <- sapply(MODELS, function(m) { r <- cell5(keys5$date[k], keys5$VI[k], m); paste0(signed(r$lst_slope, 3), stars(r$lst_p)) })
  as.data.frame(as.list(c(Date = keys5$date[k], VI = keys5$VI[k], vals)), stringsAsFactors = FALSE, col.names = c("Date", "VI", MODELS))
}))
sig5 <- do.call(rbind, lapply(seq_len(nrow(keys5)), function(k)
  sapply(MODELS, function(m) cell5(keys5$date[k], keys5$VI[k], m)$lst_p < 0.05)))
count_row <- function(v) {
  vals <- sapply(MODELS, function(m) {
    r <- cnt[cnt$sample == "all" & cnt$VI == v & cnt$model == m, ]
    paste0(r$n_lst_pos_p05, " / ", r$n_dates)
  })
  ri <- cnt[cnt$sample == "interior" & cnt$VI == v & cnt$model == MODELS[5], ]
  if (ri$n_lst_pos_p05 == 0) vals[5] <- paste0(vals[5], " (interior: 0 / ", ri$n_dates, ")")
  as.data.frame(as.list(c(Date = sprintf("%d Jul–Aug dates", ri$n_dates), VI = paste(v, "pos."), vals)),
                stringsAsFactors = FALSE, col.names = c("Date", "VI", MODELS))
}
d5 <- rbind(d5, count_row("EVI"), count_row("NDVI"))
ft5 <- base_table(d5, c(1400, 950, 1300, 1300, 1400, 1300, 1754), 3:7)
for (j in seq_along(MODELS)) {
  i <- which(sig5[, j])
  if (length(i)) ft5 <- bold(ft5, i = i, j = j + 2L, part = "body")
}
ft5 <- hline(ft5, i = nrow(keys5), border = fp_border(width = 0.5), part = "body")
ft5 <- add_header(ft5, c(h("Date"), h("VI"), h("Baseline SEM (LST)"), h("+ Same-date Zou OWF"),
                         h("+ Pre-study 2019–2021 Zou JJA WBF"), h("+ Same-date MNDWI > 0"),
                         h("+ Same-date mean MNDWI")))
write_table(ft5, 5, "Sensitivity of peak-season queen-SEM LST slopes to open-water and MNDWI covariates (all available grids, mean VI)", list(
  txt("Cells report LST slope in VI units per °C; bold indicates statistically significant slopes. Significance: NS ("),
  txt("p", italic = TRUE), txt(" ≥ 0.05), * ("), txt("p", italic = TRUE), txt(" < 0.05), ** ("),
  txt("p", italic = TRUE), txt(" < 0.01), *** ("), txt("p", italic = TRUE),
  txt(paste0(" < 0.001). Pre-study 2019–2021 Zou JJA WBF is temporally independent of 2022–2024 VI; ",
             "MNDWI > 0 and continuous mean MNDWI are spectrally independent of NIR, red, and blue bands."))
), "Table 5.docx")

# ------------------------------------------------------------------------------
# Table S1: Fit diagnostics for settings M1–M7 at both scales
# ------------------------------------------------------------------------------
s1 <- res("sensitivity_analysis_comparison/01_scale_model_assessment_comparison.csv")
s1 <- s1[order(match(s1$scale, names(SCALE)), s1$setting, s1$VI), ]
ds1 <- data.frame(
  Scale = ifelse(!duplicated(s1$scale), SCALE[s1$scale], ""),
  Setting = s1$setting, VI = s1$VI,
  fits = format(s1$n_models, big.mark = ",", trim = TRUE), fitted = pct(s1$pct_fitted),
  obs = as.character(s1$median_n),
  r2 = num(s1$median_R2, 3), rmse = num(s1$median_common_RMSE, 4), ratio = num(s1$pct_ratio6, 1),
  dsos = num(s1$disagreement_SOS20, 1), deos = num(s1$disagreement_EOS20, 1),
  lsos = num(s1$limited_SOS20, 1), leos = num(s1$limited_EOS20, 1),
  stringsAsFactors = FALSE)
fts1 <- base_table(ds1, c(1000, 700, 600, 650, 650, 750, 700, 750, 700, 700, 700, 652, 652), 4:13)
m7 <- which(ds1$Setting == "M7" & ds1$VI == "EVI")
for (i in m7) for (j in 10:11) fts1 <- compose(fts1, i = i, j = j, value = as_paragraph(as_chunk("—"), as_sup("e")))
fts1 <- add_header(fts1, c(h("Scale"), h("Setting"), h("VI"), H(list("Fits ("), list("n", TRUE), list(")")),
                           h("Fitted (%)"), H(list("Median obs. ("), list("n", TRUE), list(")")),
                           H(list("Median "), list("R", TRUE), list("2", FALSE, TRUE)),
                           H(list("Median common RMSE"), list("a", FALSE, TRUE)),
                           H(list("Rate-ratio bound (%)"), list("b", FALSE, TRUE)),
                           H(list("SOS20 disagr. (d)"), list("c", FALSE, TRUE)),
                           H(list("EOS20 disagr. (d)"), list("c", FALSE, TRUE)),
                           H(list("Limited SOS20 (%)"), list("d", FALSE, TRUE)),
                           H(list("Limited EOS20 (%)"), list("d", FALSE, TRUE))))
write_table(fts1, "S1", "Fit diagnostics for Beck double-logistic settings M1–M7 at the 120 m grid and 30 m pixel scales", list(
  txt(paste0("Settings are defined in Table 2. Fits are grid- or pixel-years for 2022–2024 (40 grids × 3 years; 640 pixels × 3 years); ",
             "obs., observations per fit after screening; disagr., cross-setting disagreement. ")),
  txt("a", sup = TRUE), txt("Root-mean-square error calculated on the common observation set retained under M2, so that settings are compared on the same observations. "),
  txt("b", sup = TRUE), txt("Percentage of fits in which the ratio of the senescence-rate to green-up-rate parameter reached the bound of 6. "),
  txt("c", sup = TRUE), txt("Median absolute difference (days) between the estimate from each setting and the estimates from the other settings among M1–M6 for the same grid- or pixel-year. "),
  txt("d", sup = TRUE), txt("Percentage of estimates whose bracketing observation gap exceeded 32 days, or that were extrapolated or undefined. "),
  txt("e", sup = TRUE), txt("M7 was not included in the cross-setting comparison.")
), "Table S1.docx")

# ------------------------------------------------------------------------------
# Table S2: all 16 July–August dates (Excel workbook, two sheets)
# ------------------------------------------------------------------------------
a <- res("zou_additional_analyses/03_sem_covariate_comparison_16dates.csv")
b <- res("spatial_vi_aggregation/summer_mean_median_models.csv")
SAMPLE <- c(all = "All grids", interior = "Interior grids")
SUMMARY <- c(pixel_mean = "Mean", pixel_median = "Median")
MODEL <- c("1_Baseline_SEM" = "Baseline (LST only)", "2_SameDate_Zou_OWF" = "Same-date Zou OWF",
           "3_PreStudy_Zou_JJA_WBF" = "Pre-study Zou JJA WBF (2019–2021)",
           "4_SameDate_MNDWI_gt0" = "Same-date MNDWI > 0 fraction", "5_SameDate_Mean_MNDWI" = "Same-date mean MNDWI")
INDEP <- c("None (LST only)" = "—",
           "Same-date (uses MNDWI, NDVI, EVI)" = "Same date; shares NDVI/EVI bands",
           "Temporally independent (2019-2021)" = "Temporally independent (2019–2021)",
           "Spectrally independent (Green, SWIR1)" = "Spectrally independent (Green, SWIR1)",
           "Spectrally independent continuous (Green, SWIR1)" = "Spectrally independent (Green, SWIR1)")
yn <- function(x) ifelse(as.logical(x), "Yes", "No")
a <- a[order(a$date, a$VI, a$sample, a$summary, a$model), ]
b <- b[order(b$date, b$VI, b$sample, b$summary), ]
s2a <- data.frame(
  "Date" = as.Date(a$date), "VI" = a$VI, "Sample" = unname(SAMPLE[a$sample]), "Grid summary" = unname(SUMMARY[a$summary]),
  "Model" = unname(MODEL[a$model]), "Covariate independence" = unname(INDEP[a$independence]), "Table 3 date" = yn(a$table2),
  "n" = a$n, "r (LST, covariate)" = a$cor_lst_cov, "VIF (LST)" = a$vif_lst,
  "LST slope" = a$lst_slope, "LST SE" = a$lst_se, "LST p" = a$lst_p, "LST 95% CI lower" = a$lst_lo95, "LST 95% CI upper" = a$lst_hi95,
  "Covariate slope" = a$cov_slope, "Covariate SE" = a$cov_se, "Covariate p" = a$cov_p,
  "λ" = a$lambda, "SEM AIC" = a$aic_sem, "Residual Moran p" = a$resid_moran_p,
  "ΔAIC vs. baseline" = a$delta_aic_vs_base, "LST slope change vs. baseline (%)" = a$pct_slope_change,
  "Status" = ifelse(a$status == "ok", "OK", "Not estimable (constant covariate)"),
  check.names = FALSE, stringsAsFactors = FALSE)
s2b <- data.frame(
  "Date" = as.Date(b$date), "VI" = b$VI, "Sample" = unname(SAMPLE[b$sample]), "Grid summary" = unname(SUMMARY[b$summary]),
  "Table 3 date" = yn(b$table2), "All 40 grids complete" = yn(b$complete), "n" = b$n,
  "Pearson r" = b$pearson_r, "OLS slope" = b$ols_slope, "OLS SE" = b$ols_se, "OLS p" = b$ols_p, "OLS adjusted R²" = b$ols_adj_r2,
  "OLS residual Moran I" = b$ols_moran_i, "OLS residual Moran p" = b$ols_moran_p,
  "SEM slope" = b$sem_slope, "SEM SE" = b$sem_se, "SEM p" = b$sem_p, "λ" = b$sem_lambda,
  "ΔAIC (SEM − OLS)" = b$sem_aic_difference, "LR test p" = b$sem_lr_p,
  "SEM residual Moran I" = b$sem_moran_i, "SEM residual Moran p" = b$sem_moran_p,
  check.names = FALSE, stringsAsFactors = FALSE)
REPO <- "https://github.com/holidaycho/upo-wetland-aquatic-phenology"
notes_a <- c(
  "Each row is one SEM of grid vegetation index (VI) on Landsat LST, alone (baseline) or with one open-water covariate. All grids: 40 grids (39 on 30 July 2024); interior grids: 34 grids excluding the six eastern grids.",
  "Grid summary: mean or median of the 16 constituent 30 m pixels. Table 3 date: one of the six dates reported in Table 3; Table 5 summarizes all rows.",
  "OWF, same-date Zou open-water fraction; JJA WBF, June–August water body frequency (Zou et al., 2017, 2018); VIF, variance inflation factor of LST; λ, spatial error parameter; p values are Wald tests.",
  "ΔAIC vs. baseline is AIC of the covariate model minus AIC of the baseline SEM for the same date, VI, sample, and summary (negative = better fit). Not estimable: the covariate was constant across grids on that date (no interior open water).",
  sprintf("Source: Results/zou_additional_analyses/03_sem_covariate_comparison_16dates.csv (%s).", REPO))
notes_b <- c(
  "Each row compares OLS and queen-contiguity SEM regressions of grid VI on Landsat LST without open-water covariates. All grids: 40 grids (39 on 30 July 2024); interior grids: 34 grids excluding the six eastern grids.",
  "Grid summary: mean or median of the 16 constituent 30 m pixels. Table 3 date: one of the six dates reported in Table 3. All 40 grids complete: all grids had 16 valid NDVI, EVI, and LST pixels.",
  "λ, spatial error parameter; ΔAIC (SEM − OLS) negative values favour the SEM; LR test p, likelihood-ratio test of λ = 0; Moran p values test residual spatial autocorrelation.",
  sprintf("Source: Results/spatial_vi_aggregation/summer_mean_median_models.csv (%s).", REPO))
P_FMT <- '[<0.001]"<0.001";0.000'
FMT <- list("n" = "0", "r (LST, covariate)" = "0.000", "VIF (LST)" = "0.00", "LST slope" = "0.0000", "LST SE" = "0.0000",
            "LST p" = P_FMT, "LST 95% CI lower" = "0.0000", "LST 95% CI upper" = "0.0000", "Covariate slope" = "0.0000",
            "Covariate SE" = "0.0000", "Covariate p" = P_FMT, "λ" = "0.000", "SEM AIC" = "0.00", "Residual Moran p" = P_FMT,
            "ΔAIC vs. baseline" = "0.00", "LST slope change vs. baseline (%)" = "0.0",
            "Pearson r" = "0.000", "OLS slope" = "0.0000", "OLS SE" = "0.0000", "OLS p" = P_FMT, "OLS adjusted R²" = "0.000",
            "OLS residual Moran I" = "0.000", "OLS residual Moran p" = P_FMT, "SEM slope" = "0.0000", "SEM SE" = "0.0000",
            "SEM p" = P_FMT, "ΔAIC (SEM − OLS)" = "0.00", "LR test p" = P_FMT, "SEM residual Moran I" = "0.000",
            "SEM residual Moran p" = P_FMT)
WIDTH <- c("Date" = 11, "VI" = 6, "Sample" = 13, "Grid summary" = 9, "Model" = 30, "Covariate independence" = 32, "Status" = 30)

wb <- createWorkbook()
modifyBaseFont(wb, fontSize = 10, fontName = FONT)
add_sheet <- function(name, title, df, notes, freeze_col) {
  addWorksheet(wb, name)
  writeData(wb, name, title, startRow = 1)
  addStyle(wb, name, createStyle(textDecoration = "bold", fontSize = 12, fontName = FONT), rows = 1, cols = 1)
  writeData(wb, name, df, startRow = 3, keepNA = FALSE)
  nc <- ncol(df); last <- nrow(df) + 3L
  text_cols <- which(vapply(df, function(x) is.character(x) || inherits(x, "Date"), logical(1)))
  addStyle(wb, name, createStyle(textDecoration = "bold", wrapText = TRUE, valign = "bottom", halign = "center",
                                 border = "TopBottom", fontName = FONT), rows = 3, cols = seq_len(nc), gridExpand = TRUE)
  addStyle(wb, name, createStyle(textDecoration = "bold", wrapText = TRUE, valign = "bottom", halign = "left",
                                 border = "TopBottom", fontName = FONT), rows = 3, cols = text_cols, gridExpand = TRUE)
  for (j in seq_len(nc)) {
    cn <- names(df)[j]
    fmt <- if (inherits(df[[j]], "Date")) "yyyy-mm-dd" else if (!is.null(FMT[[cn]])) FMT[[cn]] else "GENERAL"
    addStyle(wb, name, createStyle(numFmt = fmt, halign = if (j %in% text_cols) "left" else "center", fontName = FONT),
             rows = 4:last, cols = j, gridExpand = TRUE)
  }
  addStyle(wb, name, createStyle(border = "bottom"), rows = last, cols = seq_len(nc), gridExpand = TRUE, stack = TRUE)
  writeData(wb, name, data.frame(x = notes), startRow = last + 2L, colNames = FALSE)
  setColWidths(wb, name, cols = seq_len(nc), widths = ifelse(names(df) %in% names(WIDTH), WIDTH[names(df)], 11))
  setRowHeights(wb, name, rows = 3, heights = 42)
  freezePane(wb, name, firstActiveRow = 4, firstActiveCol = freeze_col)
}
add_sheet("S2a Open-water SEMs",
          "Table S2a. Queen-contiguity spatial error models of vegetation index on LST with and without open-water covariates, all 16 July–August dates",
          s2a, notes_a, 6)
add_sheet("S2b Mean vs median",
          "Table S2b. OLS and spatial error models of grid-mean and grid-median vegetation index on LST, all 16 July–August dates",
          s2b, notes_b, 5)
saveWorkbook(wb, file.path(OUT_DIR, "Table S2.xlsx"), overwrite = TRUE)
cat("Saved Table S2.xlsx\n")
cat("Tables written to", normalizePath(OUT_DIR), "\n")
