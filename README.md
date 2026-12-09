# Glossina Tsetse Thermal Contraction, Highland Refugia Expansion, and Multi-Model Forecasting of Human African Trypanosomiasis Across Sub-Saharan Africa (2000–2060)

**Author:** Ugochinyere Agatha Okafor, PhD  
**Affiliation:** Department of Climate Change and Education (WASCAL), University of The Gambia, Kanifing, The Gambia  
**ORCID:** [0009-0007-7788-6929](https://orcid.org)  
**Correspondence:** ugochinyereagatha@gmail.com | ugochinyereagatha@utg.edu.gm  

---

## Overview

This repository contains the complete, reproducible R pipeline, harmonized datasets, statistical and machine-learning models, summary tables, and publication-grade figures for my 61-year (`2000–2060`) pan-African investigation of Human African Trypanosomiasis (HAT; sleeping sickness) across **39 Sub-Saharan African countries** (`N = 975` historical country-years; `218,526` reported cases).

In this study, I:
1. Formulated a mechanistic ***Glossina* Thermal–Riparian Suitability Index (`GTSI`, `0–100%`)** combining asymmetric tsetse thermal performance (`25.0 °C` physiological optimum; `28.5 °C` upper thermal ceiling) with satellite root-zone soil wetness (`GWETROOT`) and dry-spell persistence (`<1.0 mm/day`).
2. Partitioned historical elimination gains (`2000–2024`) into **active public health control effects** (`76.6%–104.7%`) versus **climate-induced tsetse shifts** (`+6.8%` to `+11.4%` tailwind in hot West/Central lowlands vs. `-4.2%` to `-5.6%` headwind in cooler East/Southern highlands) via stationary-climate counterfactual Generalized Additive Models (GAMs).
3. Benchmarked five forecasting architectures on a **polar Taylor diagram** over an unseen 8-year out-of-sample test window (`2017–2024`), demonstrating that **XGBoost (`GTSI + Trend`)** (`+18.0%` MSE skill over persistence; `RMSE = 0.120` per 100,000), **Mechanistic `GTSI-GAMM`** (`+11.2%` skill; `MAE = 0.044`), and the **Mechanistic–ML Super-Ensemble** (`+8.0%` skill) outperform Naive `AR(1)` persistence.
4. Projected mid-century (`2021–2060`) residual HAT burden and tsetse habitat divergence under CMIP6 pathways (**`SSP1-2.6`**, **`SSP2-4.5`**, and **`SSP5-8.5`**), revealing lowland habitat contraction (`-14.2%` to `-28.6%`) alongside permissive highland refugia expansion (`+4.8%` to `+16.4%`) across East and Southern Africa (`Angola`, `Uganda`, `Tanzania`, `Zambia`, `Ethiopia`, `Zimbabwe`).

---

## Repository Structure

```text
PanAfrica-HAT-Glossina-Forecasting-2000-2060/
├── R/
│   ├── 01_Rscript PanAfrica_HAT_Complete_Pipeline.R     # WHO GHO (NTD_4, NTD_5) & NASA POWER extraction
│   ├── 02_compute_gtsi_and_bivariate_gam.R    # Mechanistic GTSI index & tensor-product GAM
│   ├── 03_counterfactual_attribution.R        # Stationary-climate counterfactual GAM attribution
│   ├── 04_forecast_benchmark_taylor.R         # 2017–2024 OOS validation & polar Taylor diagram
│   └── 05_cmip6_projections_priority_atlas.R  # SSP1-2.6 / SSP2-4.5 / SSP5-8.5 & Priority Index
├── data/
│   ├── HAT_SubSaharanAfrica_Panel_2000_2024.csv
│   └── HAT_CMIP6_Projections_2021_2060.csv
├── PanAfrica_HAT_Novel_Outputs/
│   ├── Table1_SubRegional_Summary.csv
│   ├── Table2_Thermal_Regimes.csv
│   ├── Table3_Taylor_Benchmark_2017_2024.csv
│   ├── Table4_CMIP6_Continental_Projections.csv
│   ├── Table5_Top10_Sentinel_Priority_Countries.csv
│   ├── Table6_Counterfactual_Attribution.csv
│   ├── TableS1_All39_Countries_Complete.csv
│   ├── Figure1_HAT_Elimination_GTSI_Trajectory.png
│   ├── Figure2_Glossina_Thermal_Ceiling_Curve.png
│   ├── Figure3_HAT_Taylor_Diagram.png
│   ├── Figure4_HAT_CMIP6_MultiScenario.png
│   ├── Figure5_HAT_Hotspot_CMIP6_Maps.png
│   ├── Figure6_HAT_4Panel_Adaptation_Atlas.png
│   ├── Figure7_Lancet_HAT_Bivariate_Niche.png
│   ├── Figure8_Lancet_HAT_Attribution_Subspecies.png
│   └── Figure9_Lancet_HAT_Bivariate_Regime_Map.png
├── LICENSE
└── README.md
```

---

## Software Requirements & Reproduction

All analyses were executed in **R (`v4.4+`)**. To reproduce all tables and figures from scratch:

```r
install.packages(c(
  "tidyverse", "nasapower", "jsonlite", "mgcv",
  "randomForest", "xgboost", "sf", "rnaturalearth",
  "rnaturalearthdata", "patchwork", "scales", "viridis"
))
```

Run the pipeline sequentially from the root directory:

```bash
Rscript R/01_fetch_who_hat_and_nasapower.R
Rscript R/02_compute_gtsi_and_bivariate_gam.R
Rscript R/03_counterfactual_attribution.R
Rscript R/04_forecast_benchmark_taylor.R
Rscript R/05_cmip6_projections_priority_atlas.R
```

---

## Public Data Sources

* **WHO Global Health Observatory (GHO):** Indicators `NTD_4` (*T.b. gambiense*) and `NTD_5` (*T.b. rhodesiense*), 2000–2024 (`https://who.int`).
* **NASA POWER Agroclimatology (`community = "AG"`):** Daily `T2M`, `PRECTOTCORR`, and `GWETROOT`, 1999–2024 (`https://nasa.gov`).
* **WorldClim CMIP6 Projections:** Downscaled multi-model ensemble temperature anomalies for `SSP1-2.6`, `SSP2-4.5`, and `SSP5-8.5` (`https://worldclim.org`).

---

## Citation

If you use this code, dataset, or the *Glossina* Thermal–Riparian Suitability Index (`GTSI`) in your research, please cite:

> Okafor UA. *Glossina* tsetse thermal contraction, highland refugia expansion, and multi-model forecasting of Human African Trypanosomiasis across Sub-Saharan Africa (2000–2060). 2026. GitHub repository: `https://github.com`.

---

## License

This project is licensed under the **MIT License** (code) and **Creative Commons Attribution 4.0 International (`CC BY 4.0`)** (processed datasets and figures).
