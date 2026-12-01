# Reproducible random streams and locale for this standalone script.
RNGkind("L'Ecuyer-CMRG")
set.seed(42)
invisible(Sys.setlocale("LC_TIME", "C"))

# ==============================================================================
# 08_zou_open_water_sem.R
#
# Purpose:
#   Fit queen-contiguity ML spatial error models (SEMs) adding same-date Zou
#   et al. (2017, 2018) open-surface water fraction across all complete dates,
#   16 July–August dates, and Table 2 dates, and generate the 30 m Table 2
#   open-water pixel classification map (Figure S8b; Manuscript Sections 2.3,
#   2.5, 3.4; Table 4; Figure S8).
#
# Inputs (read-only; prefers Results/extracted_data/ from script 01, falling back to data/input/ for VI_LST CSVs):
#   - VI_LST_pixel_30m.csv
#   - VI_LST_grid_120m.csv
#   - Results/spatial_vi_aggregation/grid_vi_distributions.csv
#   - Results/spatial_vi_aggregation/mean_median_spatial_models.csv
#
# Outputs (Results/zou_open_water_sem/):
#   - all_dates.csv
#   - table2_dates.csv
#   - table2_open_water_pixels.png (copied to Figure_S8b_table2_open_water_pixels.png)
#   - sessionInfo.txt
# ==============================================================================
out <- "Results/zou_open_water_sem"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# 1. Import identical Moran/SEM and paired-comparison helpers from scripts 04 & 07
load_function <- function(file, name) {
  expr <- parse(file, encoding = "UTF-8")
  found <- Filter(function(x) is.call(x) && identical(x[[1]], quote(`<-`)) &&
                    identical(x[[2]], as.name(name)), as.list(expr))
  stopifnot(length(found) == 1L)
  eval(found[[1]], .GlobalEnv)
}
for (fn in c("moran_global_analytic", "fit_sem_ml"))
  load_function("src/04_spatial_vi_aggregation.R", fn)
load_function("src/07_ndvi_threshold_sem.R", "fit_pair")

# 2. Load extracted datasets & verify optical/LST consistency across inputs
resolve_extracted <- function(name) {
  p <- file.path("Results/extracted_data", name)
  if (file.exists(p)) p else file.path("data/input", name)
}
px <- read.csv(resolve_extracted("VI_LST_pixel_30m.csv"))
gr <- read.csv(resolve_extracted("VI_LST_grid_120m.csv"))
vi <- read.csv("Results/spatial_vi_aggregation/grid_vi_distributions.csv")
reference <- read.csv("Results/spatial_vi_aggregation/mean_median_spatial_models.csv")
stopifnot(!anyDuplicated(gr[c("date","id")]), !anyDuplicated(vi[c("date","id","VI")]))
# Check that the spatial outcomes and LST were built from the same extraction.
check <- merge(vi, gr[c("date","id","kelvin","evi","ndvi")], by=c("date","id"))
expected_vi <- ifelse(check$VI == "EVI", check$evi, check$ndvi) / 10000
stopifnot(nrow(check) == nrow(vi), all(abs(check$pixel_mean - expected_vi) < 1e-8),
          all(abs(check$LST_C - (check$kelvin - 273.15)) < 1e-8))
# 3. Build 120 m queen-contiguity matrix & fit baseline vs. Zou OWF SEMs
layout <- unique(px[c("pixel_id","grid_id","x","y")])
centres <- aggregate(cbind(x,y) ~ grid_id, layout, mean)
dx <- abs(outer(centres$x, centres$x, "-"))
dy <- abs(outer(centres$y, centres$y, "-"))
queen <- 1 * (dx <= 120 & dy <= 120 & dx + dy > 0)
dimnames(queen) <- list(centres$grid_id, centres$grid_id)
fractions <- subset(gr, n_classified == 16L,
                    c(date,id,n_open_water,open_water_fraction))
names(fractions)[3:4] <- c("n_below","fraction") # fit_pair input names
matched <- merge(vi, fractions, by=c("date","id"))
rows <- lapply(split(matched, interaction(matched$date, matched$VI, drop=TRUE)), function(cell) {
  do.call(rbind, lapply(c("all","interior"), function(sample) {
    g <- if (sample == "interior") subset(cell, !eastern) else cell
    ids <- as.character(g$id)
    active <- rowSums(queen[ids,ids,drop=FALSE]) > 0
    g <- g[active,]
    if (nrow(g) < 5) return(NULL)
    rows <- do.call(rbind, lapply(c("pixel_mean","pixel_median"), function(y) fit_pair(g,y,sample)))
    rows$n_isolated_excluded <- sum(!active)
    rows
  }))
})
models <- do.call(rbind, rows)
names(models)[match(c("n_grids_below","n_pixels_below","vi_summary"),names(models))] <-
  c("n_grids_with_open_water","n_open_water_pixels","summary")
models <- merge(reference[c("date","VI","sample","summary","n","table2","july_august")],
                models, by=c("date","VI","sample","summary"), all.x=TRUE,
                suffixes=c("_original",""))
models$status[is.na(models$status)] <- "insufficient matched neighboring grids"
models$lower95 <- models$adjusted_slope - 1.96 * models$adjusted_se
models$upper95 <- models$adjusted_slope + 1.96 * models$adjusted_se
write.csv(models, file.path(out,"all_dates.csv"),row.names=FALSE)
write.csv(subset(models, table2),file.path(out,"table2_dates.csv"),row.names=FALSE)

# 4. Plot 30 m pixel-level Table 2 open-water classification map (Figure S8b)
water_map <- subset(px, date %in% unique(models$date[models$table2]))
water_map$class <- factor(ifelse(is.na(water_map$open_water), "Unclassified",
                                 ifelse(water_map$open_water, "Open water", "Other surface")),
                          levels = c("Open water", "Other surface", "Unclassified"))
library(ggplot2)
map <- ggplot(water_map, aes(x/1000, y/1000, fill = class)) +
  geom_tile(width = 0.03, height = 0.03) +
  facet_wrap(~date, ncol = 3) +
  coord_equal() +
  scale_fill_manual(values = c("Open water" = "#16749A", "Other surface" = "#E3C98F",
                               "Unclassified" = "#999999"), drop = FALSE) +
  labs(x = "UTM easting (km)", y = "UTM northing (km)", fill = NULL,
       title = "Open water in the Upo sampling grids",
       subtitle = "Each square represents a 30 m Landsat pixel on the indicated date.") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.grid = element_blank())
ggsave(file.path(out, "table2_open_water_pixels.png"), map, width = 10, height = 6.5,
       units = "in", dpi = 300, bg = "white")
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
