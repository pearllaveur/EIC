# ================
# DATA PREPARATION
# ================

# Required packages
library(readxl)
library(dplyr)
library(Expectrem)

# ===============================================================
# 1. CO2 EMISSIONS AND GDP-BASED CARBON INTENSITY WORLD COUNTRIES
# ===============================================================

# -----------
# Data source
# -----------
#
# The data are extracted from the EDGAR (Emissions Database
# for Global Atmospheric Research) 2025 dataset, published
# by the European Commission's Joint Research Centre (JRC).
#
# Source:
# Crippa, M., Guizzardi, D., Pagani, F., Banja, M.,
# Muntean, M., et al. (2025).
# GHG emissions of all world countries - 2025 Report.
# Publications Office of the European Union, Luxembourg.
# https://doi.org/10.2760/9816914
#
# Dataset: EDGAR_2025_GHG (2025).
# Download page:
# https://edgar.jrc.ec.europa.eu/report_2025#data_download
#
# The original Excel workbook used in this analysis is:
# "EDGAR_2025_GHG_booklet_2025.xlsx"
#
# The following two worksheets are used:
# - GHG_per_GDP_by_country: GHG emission intensity per GDP.
# - GHG_totals_by_country: total GHG emissions by country.
#
# All data refer to the year 2024.


# Import data
file <- "EDGAR_2025_GHG_booklet_2025.xlsx"

# Carbon intensity:
# tonnes of CO2-equivalent per thousand USD of GDP
# (t CO2eq / kUSD / year)
CO2perGDP <- read_excel(
  file,
  sheet = "GHG_per_GDP_by_country"
)

# Total GHG emissions:
# million tonnes of CO2-equivalent per year
# (Mt CO2eq / year)
CO2 <- read_excel(
  file,
  sheet = "GHG_totals_by_country"
)

# Preparing carbon intensity data
CO2perGDP <- CO2perGDP %>%
  # Convert the 2024 column to numeric format
  mutate(
    `2024` = as.numeric(`2024`)
  ) %>%
  # Remove observations containing missing values
  na.omit() %>%
  # Exclude regional and global aggregates
  # (EU27 and global total)
  filter(!Country %in% c("EU27", "GLOBAL TOTAL")) %>%
  # Retain only the country identifier, country name,
  # and 2024 carbon intensity
  dplyr::select(`EDGAR Country Code`,Country,`2024`) %>%
  # Rename the 2024 variable
  rename(
    CO2perGDP_2024 = `2024`
  )

# Preparing total GHG emissions data
CO2 <- CO2 %>%
  mutate(`2024` = as.numeric(`2024`)) %>%
  na.omit() %>%
  filter(!Country %in% c("EU27", "GLOBAL TOTAL")) %>%
  dplyr::select(`EDGAR Country Code`,Country,`2024`) %>%
  rename(CO2_2024_Mt = `2024`) %>%
  # Convert total emissions from million tonnes
  # to tonnes of CO2-equivalent
  mutate(CO2_2024 = CO2_2024_Mt * 10^6) %>%
  # Remove the original variable expressed in Mt
  dplyr::select(-CO2_2024_Mt)

# Merging the two data sets and retrieving GDP
data <- left_join(
  CO2perGDP,
  CO2,
  by = "EDGAR Country Code",
  suffix = c("", "_CO2")
) %>%
  # GDP (kUSD) = Total GHG emissions (tonnes CO2eq)
  #              / Carbon intensity (t CO2eq / kUSD)
  #
  # Resulting GDP values expressed in thousands of US dollars (kUSD)
  mutate(
    GDP = CO2_2024 / CO2perGDP_2024
  ) %>%
  # Exclude countries with a GDP below 1 billion USD (i.e. GDP < 10^6 kUSD)
  # This restriction removes countries with very small
  # economies from the subsequent analysis.
  filter(GDP > 10^6)


# Exporting the final carbon intensity variable
# Save the 2024 country-level carbon intensity values.
#
# Final unit: t CO2eq / kUSD / year
#
# The resulting RDS file is used as an input for subsequent analyses.
saveRDS(data$CO2perGDP_2024,file="CO2perGDP_2024_final.rds")

##############################
# 2. SYNTHETIC INCOME DATASETS
##############################

# Loading the synthetic data sets
#
# Synthetic income data sets are provided by the Expectrem R package.
data("austria")
data("belgium") 
data("finland")
data("france")
data("greece")
data("italy")
data("netherlands")
data("namibia")
data("southafrica")


# Extracting positive income observations
#
# For each country, observations with non-positive values are excluded.
#
# The resulting country-specific data sets are saved as
# individual RDS files for subsequent analyses.
X1 <- austria$V1[austria$V1>0]
saveRDS(X1, file = "austria.rds")
X2 <- belgium$V1[belgium$V1>0]
saveRDS(X2, file = "belgium.rds")
X3 <- finland$V1[finland$V1>0]
saveRDS(X3, file = "finland.rds")
X4 <- france$V1[france$V1>0]
saveRDS(X4, file = "france.rds")
X5 <- greece$V1[greece$V1>0]
saveRDS(X5, file = "greece.rds")
X6 <- italy$V1[italy$V1>0]
saveRDS(X6, file = "italy.rds")
X7 <- netherlands$V1[netherlands$V1>0]
saveRDS(X7, file = "netherlands.rds")
X8 <- namibia[namibia>0]
saveRDS(X8, file = "namibia.rds")
X9 <- southafrica[southafrica>0]
saveRDS(X9, file = "southafrica.rds")
