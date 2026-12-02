library(tidyverse)
library(vegan)

temp <- readRDS("data/raw/water_temperature.rds")$TSW_30min
flow <- readRDS("data/raw/discharge.rds")$csd_15_min
light <- readRDS("data/raw/par.rds")$PARWS_30min

temp %>%
  select(siteID, horizontalPosition, startDateTime, surfWaterTempMean, finalQF) %>%
  head(3)

temp %>%
  count(siteID, horizontalPosition)

table(temp$finalQF)

inv <- readRDS("data/raw/macroinvertebrates.rds")

visits <- inv$inv_fieldData %>%
  mutate(
    month = month(collectDate),
    bout = case_when(
      month %in% c(3, 4) ~ "spring",
      month == 7 ~ "summer",
      month %in% c(9, 10) ~ "fall"
    )
  ) %>%
  group_by(siteID, bout) %>%
  summarise(visit_date = min(collectDate), .groups = "drop")

visits

temp_good <- temp %>%
  filter(finalQF == 0) %>%
  inner_join(visits, by = "siteID", relationship = "many-to-many")

dim(temp_good)

temp_window <- temp_good %>%
  filter(startDateTime >= visit_date - 30 * 24 * 60 * 60,
         startDateTime < visit_date)

dim(temp_window)

temp_window %>%
  count(siteID, bout) %>%
  head(3)

temp_visit <- temp_window %>%
  group_by(siteID, bout) %>%
  summarise(temperature = mean(surfWaterTempMean, na.rm = TRUE), .groups = "drop")

head(temp_visit, 3)

flow_visit <- flow %>%
  filter(dischargeFinalQF == 0) %>%
  inner_join(visits, by = "siteID", relationship = "many-to-many") %>%
  filter(startDateTime >= visit_date - 30 * 24 * 60 * 60,
         startDateTime < visit_date) %>%
  group_by(siteID, bout) %>%
  summarise(discharge = mean(dischargeContinuous, na.rm = TRUE), .groups = "drop")

light_visit <- light %>%
  filter(PARFinalQF == 0) %>%
  inner_join(visits, by = "siteID", relationship = "many-to-many") %>%
  filter(startDateTime >= visit_date - 30 * 24 * 60 * 60,
         startDateTime < visit_date) %>%
  group_by(siteID, bout) %>%
  summarise(par = mean(PARMean, na.rm = TRUE), .groups = "drop")

habitat <- visits %>%
  left_join(temp_visit, by = c("siteID", "bout")) %>%
  left_join(flow_visit, by = c("siteID", "bout")) %>%
  left_join(light_visit, by = c("siteID", "bout"))

habitat %>%
  select(-visit_date) %>%
  mutate(across(c(temperature, discharge, par), ~ round(.x, 1)))

habitat <- habitat %>%
  mutate(log_discharge = log10(discharge))

saveRDS(habitat, "data/processed/habitat.rds")

round(cor(habitat[, c("temperature", "log_discharge", "par")]), 2)
