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

labels <- readRDS("data/processed/macroinvertebrate_labels.rds")
nmds <- readRDS("data/processed/macroinvertebrate_nmds.rds")

env <- labels %>%
  left_join(habitat, by = c("siteID", "bout")) %>%
  select(temperature, log_discharge, par) %>%
  as.data.frame()

rownames(env) <- paste(labels$siteID, labels$bout, sep = "_")

identical(rownames(env), rownames(scores(nmds, display = "sites")))

set.seed(42)
ef <- envfit(nmds, env, permutations = 999)
ef

arrows_df <- as.data.frame(scores(ef, display = "vectors")) %>%
  mutate(variable = rownames(.))

mul <- ordiArrowMul(ef)

scores_df <- as.data.frame(scores(nmds, display = "sites")) %>%
  mutate(site = labels$siteID, bout = labels$bout)

p_inv_env <- ggplot(scores_df, aes(x = NMDS1, y = NMDS2)) +
  geom_point(aes(color = site, shape = bout), size = 3) +
  geom_segment(
    data = arrows_df %>% mutate(NMDS1 = NMDS1 * mul, NMDS2 = NMDS2 * mul),
    aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
    arrow = arrow(length = unit(0.2, "cm")), inherit.aes = FALSE
  ) +
  geom_text(
    data = arrows_df %>% mutate(NMDS1 = NMDS1 * mul * 1.1, NMDS2 = NMDS2 * mul * 1.1),
    aes(x = NMDS1, y = NMDS2, label = variable), size = 3, inherit.aes = FALSE
  ) +
  coord_equal() +
  scale_x_continuous(expand = expansion(mult = 0.2)) +
  theme_bw()

p_inv_env

ggsave("output/figures/macroinvertebrate-envfit.png", p_inv_env,
       width = 6.5, height = 5, dpi = 300)

mic_labels <- readRDS("data/processed/microbe_labels.rds")
mic_nmds <- readRDS("data/processed/microbe_nmds.rds")

mic_env <- mic_labels %>%
  left_join(habitat, by = c("siteID", "bout")) %>%
  select(temperature, log_discharge, par) %>%
  as.data.frame()

rownames(mic_env) <- paste(mic_labels$siteID, mic_labels$bout, sep = "_")

anyNA(mic_env)
#> [1] FALSE

set.seed(42)
mic_ef <- envfit(mic_nmds, mic_env, permutations = 999)
mic_ef
#>
#> ***VECTORS
#>
#>                  NMDS1    NMDS2     r2 Pr(>r)
#> temperature   -0.93150  0.36374 0.1680  0.285
#> log_discharge -0.42866 -0.90347 0.3476  0.053 .
#> par            0.94871 -0.31615 0.2232  0.174
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> Permutation: free
#> Number of permutations: 999

mic_arrows <- as.data.frame(scores(mic_ef, display = "vectors")) %>%
  mutate(variable = rownames(.))

mic_mul <- ordiArrowMul(mic_ef)

mic_scores <- as.data.frame(scores(mic_nmds, display = "sites")) %>%
  mutate(site = mic_labels$siteID, bout = mic_labels$bout)

p_mic_env <- ggplot(mic_scores, aes(x = NMDS1, y = NMDS2)) +
  geom_point(aes(color = site, shape = bout), size = 3) +
  geom_segment(
    data = mic_arrows %>% mutate(NMDS1 = NMDS1 * mic_mul, NMDS2 = NMDS2 * mic_mul),
    aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
    arrow = arrow(length = unit(0.2, "cm")), inherit.aes = FALSE
  ) +
  geom_text(
    data = mic_arrows %>% mutate(NMDS1 = NMDS1 * mic_mul * 1.1, NMDS2 = NMDS2 * mic_mul * 1.1),
    aes(x = NMDS1, y = NMDS2, label = variable), size = 3, inherit.aes = FALSE
  ) +
  coord_equal() +
  scale_x_continuous(expand = expansion(mult = 0.2)) +
  theme_bw()

p_mic_env

ggsave("output/figures/microbe-envfit.png", p_mic_env,
       width = 6.5, height = 5, dpi = 300)

results <- bind_rows(
  data.frame(community = "Macroinvertebrates", variable = names(ef$vectors$r),
             r2 = ef$vectors$r, p = ef$vectors$pvals),
  data.frame(community = "Microbes", variable = names(mic_ef$vectors$r),
             r2 = mic_ef$vectors$r, p = mic_ef$vectors$pvals)
) %>%
  mutate(r2 = round(r2, 2))

rownames(results) <- NULL
results

dir.create("output/tables")
write.csv(results, "output/tables/envfit-results.csv", row.names = FALSE)
