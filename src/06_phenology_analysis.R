# Reproducible random streams and locale for this standalone script.
RNGkind("L'Ecuyer-CMRG")
set.seed(42)
invisible(Sys.setlocale("LC_TIME", "C"))

# ==============================================================================
# 06_phenology_analysis.R
#
# Purpose:
#   Fit repeated-measures REML linear mixed-effects models (LMMs) of M4
#   phenology (SOS20, EOS20, LGS20) across all converged fits without a
#   fit-R^2 cutoff at 120 m (all 40 grids and interior 34 grids) and 30 m
#   (all 640 pixels), and generate Figure 8 and 4-row Figure 9b
#   (Manuscript Sections 2.5 & 3.3, Table 3, Figures 8 & 9b).
#
# Usage:
#   Rscript src/06_phenology_analysis.R [project_root] [output_dir]
#
# Inputs (read-only):
#   - Results/phenology_M4_120m/pheno_M4.csv
#   - Results/phenology_M4_30m/pheno_M4.csv
#
# Outputs (Results/phenology_no_fit_cutoff/):
#   - phenology_year_tests.csv
#   - Figure_08_phenology_metrics.png
#   - Figure_09b_spatial_phenology_30m_EVI.png
#   - sessionInfo.txt
# ==============================================================================
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(if (length(args)) args[1] else ".", mustWork = TRUE)
out <- if (length(args) >= 2L) args[2] else file.path(root, "Results", "phenology_no_fit_cutoff")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

library(nlme)
library(ggplot2)
east <- c(28L, 34L, 39L, 43L, 47L, 48L)
metrics <- c(SOS20 = "SOS20 (day of year)", EOS20 = "EOS20 (day of year)",
             LGS20 = "LGS20 (days)")

# ------------------------------------------------------------------------------
# 1. Repeated-measures REML LMM tests across scales and indices (Table 3)
# ------------------------------------------------------------------------------

read_fits <- function(scale) {
  fits <- read.csv(file.path(root, "Results", paste0("phenology_M4_", scale), "pheno_M4.csv"))
  subset(fits, status == "fitted")
}
p120 <- read_fits("120m")
p30 <- read_fits("30m")
samples <- list("120m_all" = p120, "120m_interior" = subset(p120, !id %in% east),
                "30m_all" = p30)
tests <- list()
for (sample_name in names(samples)) {
  for (index in c("EVI", "NDVI")) {
    fits <- subset(samples[[sample_name]], VI == index)
    fits$year_f <- factor(fits$year)
    random <- if (sample_name == "30m_all") ~ 1 | grid_id / id else ~ 1 | id
    for (metric in names(metrics)) {
      dat <- fits[is.finite(fits[[metric]]), ]
      fit <- lme(reformulate("year_f", response = metric), random = random,
                 data = dat, method = "REML")
      test <- anova(fit)["year_f", ]
      coefficients <- fixef(fit)
      tests[[length(tests) + 1L]] <- data.frame(
        sample = sample_name, VI = index, metric = metric, n = nrow(dat),
        n_units = length(unique(dat$id)), numerator_df = test$numDF,
        denominator_df = test$denDF, F = test[["F-value"]],
        p = pf(test[["F-value"]], test$numDF, test$denDF, lower.tail = FALSE),
        d23_vs_22 = unname(coefficients["year_f2023"]),
        d24_vs_22 = unname(coefficients["year_f2024"]))
    }
  }
}
write.csv(do.call(rbind, tests), file.path(out, "phenology_year_tests.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 2. Figure 8: Interannual M4 phenology boxplots (120 m grids and 30 m pixels)
# ------------------------------------------------------------------------------
scale_names <- c("120 m grids", "30 m pixels")
stacked <- rbind(transform(p120[c("VI", "year", names(metrics))], scale = scale_names[1]),
                 transform(p30[c("VI", "year", names(metrics))], scale = scale_names[2]))
long <- do.call(rbind, lapply(names(metrics), function(metric) {
  transform(stacked[c("VI", "year", "scale")], metric = metrics[[metric]],
            value = stacked[[metric]])
}))
long$metric <- factor(long$metric, levels = unname(metrics))
long$scale <- factor(long$scale, levels = scale_names)
axis_bounds <- do.call(rbind, lapply(split(long, long$metric), function(rows) {
  expand.grid(metric = unique(rows$metric), scale = scale_names, year = min(rows$year),
              value = range(rows$value, na.rm = TRUE))
}))
axis_bounds$scale <- factor(axis_bounds$scale, levels = scale_names)
fig8 <- ggplot(long, aes(factor(year), value, fill = VI)) +
  geom_blank(data = axis_bounds, aes(factor(year), value), inherit.aes = FALSE) +
  geom_boxplot(outlier.size = 0.75, na.rm = TRUE) +
  scale_fill_manual(values = c(EVI = "#0072B2", NDVI = "#009E73")) +
  facet_wrap(vars(scale, metric), nrow = 2, scales = "free_y") +
  theme_bw() + theme(legend.position = "bottom") +
  labs(title = "Annual phenology estimates from the M4 fits", x = "Year",
       y = "Day of year or duration (days)", fill = "Vegetation index")
ggsave(file.path(out, "Figure_08_phenology_metrics.png"), fig8, width = 11.5,
       height = 6.8, dpi = 300, bg = "white")

# ------------------------------------------------------------------------------
# 3. Figure 9b: 4-row 30 m EVI spatial maps (SOS20, EOS20, LGS20, continuous R2)
# ------------------------------------------------------------------------------
evi <- subset(p30, VI == "EVI")
# The stored x and y are the centers of the square 30 m optical pixels.
fields <- c(metrics, R2 = "R-squared")
maps <- lapply(names(fields), function(metric) {
  ggplot(evi, aes(x, y, fill = .data[[metric]])) +
    geom_tile(width = 30, height = 30) +
    facet_grid(. ~ year) + coord_equal() +
    scale_fill_viridis_c(na.value = "grey85", name = fields[[metric]],
                         guide = guide_colorbar(barwidth = 0.8, barheight = 3)) +
    theme_void(base_size = 11) +
    theme(strip.text = if (metric == "SOS20") element_text(face = "bold") else element_blank(),
          panel.spacing.x = grid::unit(1.2, "lines"), legend.box.margin = margin(0, 0, 0, 5))
})
maps <- lapply(maps, ggplotGrob)
shared_widths <- do.call(grid::unit.pmax, lapply(maps, function(plot) plot$widths))
for (i in seq_along(maps)) maps[[i]]$widths <- shared_widths
fig9b <- gridExtra::arrangeGrob(grobs = maps, ncol = 1,
  top = grid::textGrob("30 m EVI phenology and model fit (M4)",
                      gp = grid::gpar(fontface = "bold", fontsize = 14)))
ggsave(file.path(out, "Figure_09b_spatial_phenology_30m_EVI.png"), fig9b, width = 9,
       height = 9, dpi = 300, bg = "white")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
