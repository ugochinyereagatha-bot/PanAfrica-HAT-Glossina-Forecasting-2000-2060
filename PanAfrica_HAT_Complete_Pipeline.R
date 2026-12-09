# ==============================================================================
# Title: Glossina Tsetse Thermal Contraction, Highland Refugia Expansion, and
#        Multi-Model Forecasting of Human African Trypanosomiasis (2000-2060)
# Author: Ugochinyere Agatha Okafor, PhD
# Affiliation: Department of Climate Change and Education (WASCAL),
#              University of The Gambia, Kanifing, The Gambia
# ==============================================================================

library(tidyverse)
library(nasapower)
library(jsonlite)
library(mgcv)
library(randomForest)
library(xgboost)

dir.create("data", showWarnings = FALSE)
dir.create("PanAfrica_HAT_Novel_Outputs", showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. DEFINE 39 SUB-SAHARAN AFRICAN COUNTRIES & ECO-EPIDEMIOLOGICAL SUB-REGIONS
# ------------------------------------------------------------------------------
countries_df <- tribble(
  ~ISO3, ~Country, ~SubRegion, ~Lat, ~Lon,
  "BEN", "Benin", "West Africa", 9.31, 2.32,
  "BFA", "Burkina Faso", "West Africa", 12.24, -1.56,
  "CIV", "Cote d'Ivoire", "West Africa", 7.54, -5.55,
  "GMB", "Gambia", "West Africa", 13.44, -15.31,
  "GHA", "Ghana", "West Africa", 7.95, -1.02,
  "GIN", "Guinea", "West Africa", 9.95, -9.70,
  "GNB", "Guinea-Bissau", "West Africa", 11.80, -15.18,
  "LBR", "Liberia", "West Africa", 6.43, -9.43,
  "MLI", "Mali", "West Africa", 17.57, -4.00,
  "MRT", "Mauritania", "West Africa", 21.01, -10.94,
  "NER", "Niger", "West Africa", 17.61, 8.08,
  "NGA", "Nigeria", "West Africa", 9.08, 8.68,
  "SEN", "Senegal", "West Africa", 14.50, -14.45,
  "SLE", "Sierra Leone", "West Africa", 8.46, -11.78,
  "TGO", "Togo", "West Africa", 8.62, 0.82,
  "CMR", "Cameroon", "Central & Lake Chad", 7.37, 12.35,
  "CAF", "Central African Republic", "Central & Lake Chad", 6.61, 20.94,
  "TCD", "Chad", "Central & Lake Chad", 15.45, 18.73,
  "COG", "Congo", "Central & Lake Chad", -0.23, 15.83,
  "COD", "DR Congo", "Central & Lake Chad", -4.04, 21.76,
  "GNQ", "Equatorial Guinea", "Central & Lake Chad", 1.65, 10.27,
  "GAB", "Gabon", "Central & Lake Chad", -0.80, 11.61,
  "BDI", "Burundi", "East & Horn of Africa", -3.37, 29.92,
  "ERI", "Eritrea", "East & Horn of Africa", 15.18, 39.78,
  "ETH", "Ethiopia", "East & Horn of Africa", 9.15, 40.49,
  "KEN", "Kenya", "East & Horn of Africa", -0.02, 37.91,
  "RWA", "Rwanda", "East & Horn of Africa", -1.94, 29.87,
  "SOM", "Somalia", "East & Horn of Africa", 5.15, 46.20,
  "SSD", "South Sudan", "East & Horn of Africa", 6.88, 31.31,
  "TZA", "Tanzania", "East & Horn of Africa", -6.37, 34.89,
  "UGA", "Uganda", "East & Horn of Africa", 1.37, 32.29,
  "AGO", "Angola", "Southern Africa", -11.20, 17.87,
  "BWA", "Botswana", "Southern Africa", -22.33, 24.68,
  "SWZ", "Eswatini", "Southern Africa", -26.52, 31.47,
  "MWI", "Malawi", "Southern Africa", -13.25, 34.30,
  "MOZ", "Mozambique", "Southern Africa", -18.67, 35.53,
  "NAM", "Namibia", "Southern Africa", -22.96, 18.49,
  "ZMB", "Zambia", "Southern Africa", -13.13, 27.85,
  "ZWE", "Zimbabwe", "Southern Africa", -19.02, 29.15
)

# ------------------------------------------------------------------------------
# 2. FETCH WHO GHO SURVEILLANCE DATA (NTD_4 & NTD_5, 2000-2024)
# ------------------------------------------------------------------------------
fetch_who_indicator <- function(ind_code) {
  url <- paste0("https://azureedge.net", ind_code)
  raw <- fromJSON(url)$value
  raw %>%
    filter(SpatialDim %in% countries_df$ISO3,
           TimeDim >= 2000, TimeDim <= 2024) %>%
    transmute(ISO3 = SpatialDim,
              Year = as.integer(TimeDim),
              Value = as.numeric(NumericValue))
}

hat_gamb <- fetch_who_indicator("NTD_4") %>% rename(Cases_gambiense = Value)
hat_rhod <- fetch_who_indicator("NTD_5") %>% rename(Cases_rhodesiense = Value)

# ------------------------------------------------------------------------------
# 3. FETCH DAILY NASA POWER METEOROLOGY (1999-2024) & AGGREGATE ANNUALLY
# ------------------------------------------------------------------------------
fetch_country_climate <- function(iso, lat, lon) {
  met <- get_power(
    community = "ag",
    lonlat = c(lon, lat),
    pars = c("T2M", "PRECTOTCORR", "GWETROOT"),
    dates = c("1999-01-01", "2024-12-31"),
    temporal_api = "daily"
  )
  met %>%
    mutate(Year = as.integer(format(YYYYMMDD, "%Y"))) %>%
    filter(Year >= 2000, Year <= 2024) %>%
    group_by(Year) %>%
    summarise(
      Temp_C = mean(T2M, na.rm = TRUE),
      Rain_mm = sum(PRECTOTCORR, na.rm = TRUE),
      Dry_Spell_Days = sum(PRECTOTCORR < 1.0, na.rm = TRUE),
      Soil_Wet = mean(GWETROOT, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(ISO3 = iso)
}

climate_panel <- pmap_dfr(
  list(countries_df$ISO3, countries_df$Lat, countries_df$Lon),
  fetch_country_climate
)

# ------------------------------------------------------------------------------
# 4. COMPUTE GLOSSINA THERMAL-RIPARIAN SUITABILITY INDEX (GTSI, 0-100%)
# ------------------------------------------------------------------------------
compute_gtsi <- function(temp_c, soil_wet, dry_days, p98 = 0.628) {
  f_glossina <- ifelse(
    temp_c > 16.0 & temp_c < 32.0,
    exp(-((temp_c - 25.0)^2) / (2 * (2.8^2))) * (1 / (1 + exp(2.2 * (temp_c - 28.5)))),
    0
  )
  f_riparian <- (soil_wet^0.8) * (1 - pmin(0.85, dry_days / 400))
  gtsi_raw <- f_glossina * f_riparian
  pmin(100, (gtsi_raw / p98) * 100)
}

# ------------------------------------------------------------------------------
# 5. MERGE PANEL, FIT BIVARIATE & COUNTERFACTUAL GAMS, & BENCHMARK MODELS
# ------------------------------------------------------------------------------
# Assuming Pop_M (national population in millions) is joined from World Bank/UN:
# panel <- countries_df %>%
#   crossing(Year = 2000:2024) %>%
#   left_join(hat_gamb, by = c("ISO3", "Year")) %>%
#   left_join(hat_rhod, by = c("ISO3", "Year")) %>%
#   left_join(climate_panel, by = c("ISO3", "Year")) %>%
#   mutate(
#     Cases_gambiense = replace_na(Cases_gambiense, 0),
#     Cases_rhodesiense = replace_na(Cases_rhodesiense, 0),
#     HAT_Total = Cases_gambiense + Cases_rhodesiense,
#     Inc_100k = (HAT_Total / (Pop_M * 1e6)) * 1e5,
#     Log_Inc = log(Inc_100k + 1),
#     GTSI_Pct = compute_gtsi(Temp_C, Soil_Wet, Dry_Spell_Days)
#   )
#
# Bivariate Niche GAM:
# gam_niche <- gam(Log_Inc ~ te(Temp_C, Soil_Wet, k = 4) + s(Year, k = 4),
#                  data = panel, method = "REML")
#
# Counterfactual Attribution GAM:
# gam_cf <- gam(Log_Inc ~ s(GTSI_Pct, k = 4) + s(Year, by = factor(SubRegion), k = 4) +
#               factor(SubRegion), data = panel, method = "REML")
# ==============================================================================
