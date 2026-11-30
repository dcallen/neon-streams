
setwd("/Users/dca5269/Desktop/neon-streams")
list.files()

library(tidyverse)
library(vegan)

comm <- readRDS("data/processed/macroinvertebrate_community.rds")
labels <- readRDS("data/processed/macroinvertebrate_labels.rds")
nmds <- readRDS("data/processed/macroinvertebrate_nmds.rds")

nmds$stress
#> [1] 0.1361275

stressplot(nmds)

scores_df <- as.data.frame(scores(nmds, display = "sites")) %>%
  mutate(site = labels$siteID, bout = labels$bout)

head(scores_df)
#>                  NMDS1      NMDS2 site   bout
#> HOPB_fall   -0.4004553 -0.0581663 HOPB   fall
#> HOPB_spring -0.5176004 -0.5591390 HOPB spring
#> HOPB_summer -0.2462934 -0.3542647 HOPB summer
#> LECO_fall   -0.5664272 -0.2869880 LECO   fall
#> LECO_spring -1.0246712 -0.2710125 LECO spring
#> LECO_summer -0.6646503 -0.1698956 LECO summer

p_inv <- ggplot(scores_df, aes(x = NMDS1, y = NMDS2, color = site, shape = bout)) +
  geom_point(size = 3) +
  coord_equal() +
  theme_bw()

p_inv

ggsave("output/figures/macroinvertebrate-nmds.png", p_inv,
       width = 6, height = 5, dpi = 300)
