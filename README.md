# Aquatic Vegetation Phenology, Surface Temperature, and Open-Water Dynamics in Upo Wetland

Reproducible Google Earth Engine (GEE) and R workflow for:

> **Aquatic vegetation phenology and its spatial association with Landsat surface temperature and open-water cover in Upo Wetland**  
> Chang-Su Lee<sup>a</sup>, Dal-Ho Kim<sup>b</sup>, and Ki Hwan Cho<sup>c\*</sup>  
> <sup>a</sup> National Institute of Ecology, South Korea  
> <sup>b</sup> Korea Institute of Environmental Ecology, South Korea  
> <sup>c</sup> Kyungwoon University, South Korea (`khcho@ikw.ac.kr`)

---

## Overview

This repository provides the satellite export script, input datasets, and sequential R analysis pipeline used to characterize aquatic macrophyte phenology and evaluate spatial associations between Landsat land surface temperature (LST), vegetation indices, and open-surface water cover in Upo Wetland, South Korea.

- **Study area & spatial design:** Largest contiguous water body in Upo Wetland (WGS 84 / UTM Zone 52N, `EPSG:32652`), partitioned into 40 contiguous 120 m sampling grids and 640 constituent 30 m Landsat pixels (34 interior grids and 6 eastern-margin grids), plus two 120 m terrestrial reference polygons (reed and willow).
- **Satellite imagery:** Landsat 8 (`LANDSAT/LC08/C02/T1_L2`) and Landsat 9 (`LANDSAT/LC09/C02/T1_L2`) Collection 2 Level-2 (`L2SP`) scenes for WRS-2 Paths 114–115, Row 35 across `2019–2025` (`2022–2024` primary study period; `2019–2021` independent pre-study open-water baseline).
- **Core analyses:**
  - Beck double-logistic phenology sensitivity across seven preprocessing settings (`M1`–`M7`) and primary `M4` phenology modeling (`DOY 60–335`, `NDVI > -0.20`, `iters = 1`) at both 30 m and 120 m scales.
  - Cross-scale aggregation diagnostics (`mean` vs. `median` VI) and exact maximum-likelihood (ML) queen-contiguity spatial error models (SEMs) with Cliff–Ord Moran's *I* residual checks.
  - Repeated-measures REML linear mixed-effects models (LMMs), paired within-grid phenology SEMs, and open-water-stratified 30 m phenology tests.
  - Meteorological, hydrological, harmonic thermal modeling, terrestrial willow/reed comparison, and Typhoon Khanun (August 2023) disturbance/drawdown rebound analyses.
  - Open-surface water mapping (`NDVI < -0.20`, Zou et al. 2017/2018 multi-band algorithm, and spectrally independent `MNDWI`) and year-round/winter east–west spatial gradient-reversal diagnostics.

---

## Repository Structure

```text
.
├── LICENSE
├── .gitignore
├── README.md
├── src/
│   ├── Landsat_VIs_LST_Upo.js                         # GEE export of Landsat 8/9 C2 L2SP raster stacks
│   ├── 01_Image_preparation_pixel_and_grid.R          # 30 m & 120 m time-series extraction + Zou classification
│   ├── 02_Beck_phenology_sensitivity_pixel_and_grid.R # M1–M7 Beck sensitivity (120 m & 30 m)
│   ├── 03_Beck_M4_phenology_pixel_and_grid.R          # Primary M4 phenology (120 m & 30 m) + scale comparison
│   ├── 04_spatial_vi_aggregation.R                    # Mean/median aggregation, Moran's I, baseline queen SEMs
│   ├── 05_weather_and_ancillary_analyses.R            # Weather, water level, harmonic LST, Khanun, willow/reed
│   ├── 06_phenology_analysis.R                        # REML LMMs (no R^2 cutoff) + Figures 8 & 9b
│   ├── 07_ndvi_threshold_sem.R                        # Date-specific NDVI < -0.20 pixel-fraction SEM sensitivity
│   ├── 08_zou_open_water_sem.R                        # Same-date Zou open-water fraction SEMs + Figure S8b
│   ├── 09_zou_additional_analyses.R                   # Multi-year Zou WBF, MNDWI SEMs, winter reversal, Khanun
│   ├── 10_generate_figures.R                          # Publication figures -> Results/manuscript_figures/
│   └── 11_generate_tables.R                           # Publication tables -> Results/manuscript_tables/
├── data/
│   ├── input/                                         # Vector geometries, pre-extracted CSVs, AWS & gauge data
│   └── RS/                                            # Stacked 30 m Landsat GeoTIFFs (2019–2025; .gitkeep placeholder on GitHub)
└── Results/                                           # Generated tables, RDS objects, diagnostics, and figures
    ├── manuscript_figures/                            # Final 300 dpi main and supplemental figures
    └── manuscript_tables/                             # Formatted Word (Tables 1–5, S1) and Excel (Table S2) tables
```

### Input Data (`data/input/` and `data/RS/`)

- **`data/input/`**
  - Geometries (`EPSG:32652`): `Upo.gpkg`, `Upo_water.gpkg`, `Upo_wetland_grid.gpkg`, `Upo_wetland_pixels_30m.gpkg`, `WillowReed_squares_120m.gpkg`, `Streams.gpkg`, `ChangnyeongWS.gpkg`.
  - Pre-extracted satellite series (2019–2025, synced with `Results/extracted_data/` and including `MNDWI` and Zou open-water classification columns): `VI_LST_pixel_30m.csv` (640 pixels), `VI_LST_grid_120m.csv` (40 grids).
  - Meteorology & hydrology: `OBS_AWS_919_2022_2024.csv` (hourly Changnyeong AWS Station 919), `SURFACE_AWS_919_DAY_2022_2024.csv` (daily Changnyeong AWS), `river_water_level.csv` (Topyeongcheon outlet gauge), `WaterLevelGaugePoint.csv`.
- **`data/RS/`**
  - `Landsat_NDVI_Stacked_Upo_2019_2025.tif` (Int16, ×10,000)
  - `Landsat_EVI_Stacked_Upo_2019_2025.tif` (Int16, ×10,000)
  - `Landsat_MNDWI_Stacked_Upo_2019_2025.tif` (Int16, ×10,000)
  - `Landsat_LST_Stacked_Upo_2019_2025.tif` (Int16, °C ×100)
  - *Note:* These four GeoTIFF stacks (~305 MB total) are omitted from the GitHub repository due to file-size limits (with `data/RS/.gitkeep` as a placeholder) and are only required for script `01`, terrestrial willow/reed extraction in script `05` (Section 6), and spatial map panels in script `10` (Figures 4–6 and 11). They can be regenerated directly with `src/Landsat_VIs_LST_Upo.js`.

---

## Workflow & Script Reference

| Step | Script | Primary Outputs | Manuscript Reference |
| :--- | :--- | :--- | :--- |
| 0 | `src/Landsat_VIs_LST_Upo.js` | Four stacked 30 m GeoTIFFs in `data/RS/` | Section 2.3 |
| 1 | `src/01_Image_preparation_pixel_and_grid.R` | `Results/extracted_data/` (`Upo_wetland_pixels_30m.gpkg`, `VI_LST_pixel_30m.csv`, `VI_LST_grid_120m.csv`) | Section 2.3 |
| 2 | `src/02_Beck_phenology_sensitivity_pixel_and_grid.R` | `Results/sensitivity_analysis_120m/`, `Results/sensitivity_analysis_30m/`, `Results/sensitivity_analysis_comparison/` | Sections 2.4 & 3.3, Table S1, Fig. S1 |
| 3 | `src/03_Beck_M4_phenology_pixel_and_grid.R` | `Results/phenology_M4_120m/`, `Results/phenology_M4_30m/`, `Results/phenology_M4_comparison/` | Sections 2.4 & 3.3, Table 3, Fig. S7 |
| 4 | `src/04_spatial_vi_aggregation.R` | `Results/spatial_vi_aggregation/` (also provides spatial Moran/SEM helpers sourced by scripts `07`–`09`) | Sections 2.5 & 3.4, Table 2, Table S2, Figs. S3–S5 |
| 5 | `src/05_weather_and_ancillary_analyses.R` | `Results/weather_and_ancillary_analyses/` | Sections 2.1–2.5 & 3.1–3.3, Table 1, Figs. 2, 3, 11, S2, S6 |
| 6 | `src/06_phenology_analysis.R` | `Results/phenology_no_fit_cutoff/` (`phenology_year_tests.csv`, Figs. 8 & 9b) | Sections 2.5 & 3.3, Table 3, Figs. 8 & 9b |
| 7 | `src/07_ndvi_threshold_sem.R` | `Results/ndvi_threshold_sem/` (also provides `fit_pair()` imported by script `08`) | Sections 2.5 & 3.4 |
| 8 | `src/08_zou_open_water_sem.R` | `Results/zou_open_water_sem/` (`all_dates.csv`, `table2_dates.csv`, Fig. S8b) | Sections 2.3, 2.5 & 3.4, Table 4, Fig. S8 |
| 9 | `src/09_zou_additional_analyses.R` | `Results/zou_additional_analyses/` (WBF summaries, non-circular MNDWI/Zou SEMs, winter reversal, stratified LMMs, Typhoon Khanun) | Sections 2.4–2.5 & 3.2–3.4, Tables 3–4, Figs. S8–S11 |
| 10 | `src/10_generate_figures.R` | `Results/manuscript_figures/` (300 dpi PNGs for Figs. 1–9, 11, and S1–S11) | Figures 1–9, 11, S1–S11 |
| 11 | `src/11_generate_tables.R` | `Results/manuscript_tables/` (`Table 1.docx`–`Table 5.docx`, `Table S1.docx`, `Table S2.xlsx`) | Tables 1–5, S1–S2 |

---

## Requirements & Setup

### Software Environment

- **R:** Tested on R `4.6.2` (`x86_64-pc-linux-gnu`, Ubuntu 24.04.5 LTS). Every R script initializes `RNGkind("L'Ecuyer-CMRG")`, `set.seed(42)`, and `Sys.setlocale("LC_TIME", "C")` for reproducible execution.
- **Google Earth Engine:** Required only if re-exporting the Landsat raster stacks via `src/Landsat_VIs_LST_Upo.js`.

### Required R Packages

Install CRAN dependencies before running the pipeline (tested with `phenofit 0.3.11`, `sf 1.1-1`, `terra 1.9-27`, `ggplot2 4.0.3`, `dplyr 1.2.1`, `tidyr 1.3.2`, `purrr 1.2.2`, `tibble 3.3.1`, `lubridate 1.9.5`, `nlme 3.1-172`, `gridExtra 2.3.1`, `scales 1.4.0`, `officer 0.7.9`, `flextable 0.10.5`, `openxlsx 4.2.9`):

```r
install.packages(c(
  "dplyr", "tidyr", "purrr", "tibble", "lubridate",
  "ggplot2", "gridExtra", "scales",
  "sf", "terra", "nlme", "phenofit",
  "officer", "flextable", "openxlsx"
))
```

*(Base R packages `parallel`, `grid`, `grDevices`, and `tools` are also used.)*

---

## How to Reproduce

Run all scripts sequentially from the repository root directory:

```bash
Rscript src/01_Image_preparation_pixel_and_grid.R
Rscript src/02_Beck_phenology_sensitivity_pixel_and_grid.R
Rscript src/03_Beck_M4_phenology_pixel_and_grid.R
Rscript src/04_spatial_vi_aggregation.R
Rscript src/05_weather_and_ancillary_analyses.R
Rscript src/06_phenology_analysis.R
Rscript src/07_ndvi_threshold_sem.R
Rscript src/08_zou_open_water_sem.R
Rscript src/09_zou_additional_analyses.R
Rscript src/10_generate_figures.R
Rscript src/11_generate_tables.R
```

### Execution Notes

- **Running without `data/RS/*.tif`:**
  - Scripts `02`, `03`, `04`, `06`, `07`, `08`, `09`, and `11` run completely without the raster stacks; `02`–`09` prefer outputs in `Results/extracted_data/` from script `01` and automatically fall back to the pre-extracted files in `data/input/` (`VI_LST_pixel_30m.csv`, `VI_LST_grid_120m.csv`, and `Upo_wetland_pixels_30m.gpkg`), while `11` reads only the CSV summaries generated by scripts `02`–`09` (including Section 1 of script `05`).
  - Script `05` runs Sections 1–5 completely and skips Section 6 (terrestrial willow/reed extraction) with a message when `data/RS/*.tif` are absent.
  - Script `10` generates Figures 1–3, 7, 9, and S3–S5 and copies pre-generated Figures 8, 9b, S1–S2, and S6–S11, while skipping raster-backed Figures 4–6 and 11 with a message when `data/RS/*.tif` are absent.
- **Figure generation modes (`src/10_generate_figures.R`):**
  ```bash
  Rscript src/10_generate_figures.R [project_root] [out_dir] [analysis_dir] [mode]
  ```
  - `mode` accepts `all` (default), `main`, `study-map`, or `diagnostics`.
  - `study-map` mode (`Figure_01_study_area.png`) fetches Esri World Imagery XYZ tiles and Natural Earth 1:50m boundaries over HTTPS.
  - Figure 10 (1982 historical aerial photograph from the National Geographic Information Institute) is supplied separately and is not generated programmatically.
- **Table generation (`src/11_generate_tables.R`):**
  ```bash
  Rscript src/11_generate_tables.R [project_root] [out_dir]
  ```
  - Generates `Table 1.docx`–`Table 5.docx` and `Table S1.docx` (Word, one table per file) and `Table S2.xlsx` (two-sheet Excel workbook) in `Results/manuscript_tables/` from the CSV outputs of scripts `02`–`09`.

### Supplemental Tables

- **Formatted manuscript & supplemental tables:** `Results/manuscript_tables/` (`Table 1.docx`–`Table 5.docx`, `Table S1.docx`, and `Table S2.xlsx`), generated by `src/11_generate_tables.R`.

- **Monthly scene counts:** `Results/weather_and_ancillary_analyses/02_image_counts_by_month.csv`
- **Table S1 (M1–M7 Beck phenology sensitivity across 120 m and 30 m):** `Results/sensitivity_analysis_comparison/01_scale_model_assessment_comparison.csv`
- **Table S2 (16 July–August spatial models across aggregation and Zou/MNDWI covariates):** `Results/zou_additional_analyses/03_sem_covariate_comparison_16dates.csv` and `Results/spatial_vi_aggregation/summer_mean_median_models.csv`

---

## Data Sources & Attribution

- **Landsat 8/9 Collection 2 Level-2 (`L2SP`):** U.S. Geological Survey (`LANDSAT/LC08/C02/T1_L2`, `LANDSAT/LC09/C02/T1_L2`), accessed and cloud/saturation-masked via Google Earth Engine.
- **Meteorological data:** Korea Meteorological Administration (KMA) Open Meteorological Data Portal — Changnyeong Automatic Weather Station (Station 919). Note that `SURFACE_AWS_919_DAY_2022_2024.csv` is encoded in `CP949` (handled automatically in `src/05_weather_and_ancillary_analyses.R`).
- **Hydrological data:** Topyeongcheon outlet water-level gauge (`river_water_level.csv`).
- **Map basemaps (Figure 1):** Esri World Imagery and Natural Earth (1:50m).

---

## Citation & Contact

Citation and archive DOI details will be added upon manuscript acceptance. For questions regarding the code or dataset, please contact the corresponding author:

- **Ki Hwan Cho** — `khcho@ikw.ac.kr`
