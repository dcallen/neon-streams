library(tidyverse)
library(vegan)

fish <- readRDS("data/raw/fish.rds")
names(fish)
#>  [1] "categoricalCodes_20107"      "citation_20107_RELEASE-2026"
#>  [3] "fsh_bulkCount"               "fsh_fieldData"
#>  [5] "fsh_perFish"                 "fsh_perPass"
#>  [7] "issueLog_20107"              "readme_20107"
#>  [9] "validation_20107"            "variables_20107"

fish$fsh_perPass %>%
  count(eventID)
#>                            eventID  n
#> 1                   HOPB.2024.fall 12
#> 2                 HOPB.2024.spring  9
#> 3                   LECO.2024.fall 12
#> 4                 LECO.2024.spring  9
#> 5                   LEWI.2024.fall  8
#> 6                 LEWI.2024.spring  7
#> 7  LEWI.2024.spring.netCompromised  1
#> 8                   MAYF.2024.fall  4
#> 9                 MAYF.2024.spring  5
#> 10                 POSE.2024.fall  8
#> 11               POSE.2024.spring  8
#> 12                 WALK.2024.fall 12
#> 13               WALK.2024.spring 12

fish$fsh_perPass %>%
  filter(eventID == "LEWI.2024.spring.netCompromised") %>%
  select(eventID, passNumber, netIntegrity)
#>                           eventID passNumber                          netIntegrity
#> 1 LEWI.2024.spring.netCompromised          1 >10% compromised, extent not recorded

bad_event <- "LEWI.2024.spring.netCompromised"

measured <- fish$fsh_perFish %>%
  filter(eventID != bad_event) %>%
  count(eventID, scientificName, name = "count")

head(measured, 4)
#>             eventID          scientificName count
#> 1    HOPB.2024.fall   Rhinichthys atratulus   225
#> 2    HOPB.2024.fall             Salmo salar    67
#> 3    HOPB.2024.fall   Salvelinus fontinalis    51
#> 4    HOPB.2024.fall Semotilus atromaculatus   197

bulk <- fish$fsh_bulkCount %>%
  filter(eventID != bad_event) %>%
  select(eventID, scientificName, count = bulkFishCount)

head(bulk, 3)
#>            eventID     scientificName count
#> 1 HOPB.2024.spring Rhinichthys atratulus    24
#> 2 LEWI.2024.spring     Cottus girardi    79
#> 3 LEWI.2024.spring     Cottus girardi    68

sum(measured$count)
#> [1] 4335

sum(bulk$count)
#> [1] 1176

fish_counts <- bind_rows(measured, bulk) %>%
  group_by(eventID, scientificName) %>%
  summarise(count = sum(count), .groups = "drop")

nrow(fish_counts)
#> [1] 75

sum(fish_counts$count)
#> [1] 5511

n_distinct(fish_counts$scientificName)
#> [1] 35

passes <- fish$fsh_perPass %>%
  filter(eventID != bad_event) %>%
  count(eventID, name = "passes")

fish_long <- fish_counts %>%
  left_join(passes, by = "eventID") %>%
  mutate(per_pass = count / passes) %>%
  separate(eventID, into = c("siteID", "year", "bout"), sep = "\\.")

head(fish_long, 4)
#> # A tibble: 4 x 7
#>   siteID year  bout  scientificName          count passes per_pass
#>   <chr>  <chr> <chr> <chr>                   <int>  <int>    <dbl>
#> 1 HOPB   2024  fall  Rhinichthys atratulus     328     12    27.3
#> 2 HOPB   2024  fall  Salmo salar                67     12     5.58
#> 3 HOPB   2024  fall  Salvelinus fontinalis      51     12     4.25
#> 4 HOPB   2024  fall  Semotilus atromaculatus   214     12    17.8

wide <- fish_long %>%
  select(siteID, bout, scientificName, per_pass) %>%
  pivot_wider(names_from = scientificName, values_from = per_pass, values_fill = 0)

dim(wide)
#> [1] 12 37

comm <- wide %>%
  select(-siteID, -bout) %>%
  as.data.frame()

rownames(comm) <- paste(wide$siteID, wide$bout, sep = "_")

comm[1:4, 1:2]
#>             Rhinichthys atratulus Salmo salar
#> HOPB_fall                27.33333    5.583333
#> HOPB_spring              27.77778    3.111111
#> LECO_fall                27.08333    0.000000
#> LECO_spring              21.88889    0.000000

range(rowSums(comm))
#> [1] 17.83333 94.00000

sum(colSums(comm) == 0)
#> [1] 0

set.seed(42)
nmds <- metaMDS(comm, distance = "bray", k = 2, trymax = 100, trace = 0)

nmds

round(scores(nmds, display = "sites"), 1)

saveRDS(comm, "data/processed/fish_community.rds")
saveRDS(wide[, c("siteID", "bout")], "data/processed/fish_labels.rds")

