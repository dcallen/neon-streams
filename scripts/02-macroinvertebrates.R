install.packages("vegan")

library(tidyverse)
library(vegan)

inv <- readRDS("data/raw/macroinvertebrates.rds")
names(inv)

inv$inv_fieldData |>
  select(siteID, sampleID, habitatType, samplerType, benthicArea) |>
  head()

field <- inv$inv_fieldData |>
  mutate(month = month(collectDate))

field |>
  count(siteID, month) |>
  pivot_wider(names_from = month, values_from = n)

field <- inv$inv_fieldData |>
  mutate(
    month = month(collectDate),
    bout = case_when(
      month %in% c(3, 4) ~ "spring",
      month == 7 ~ "summer",
      month == 10 ~ "fall"
    )
  ) |>
  select(sampleID, siteID, bout, habitatType, samplerType, benthicArea)

field |>
  count(siteID, bout) |>
  pivot_wider(names_from = bout, values_from = n)

sum(is.na(field$bout))

counts <- inv$inv_taxonomyProcessed |>
  select(sampleID, scientificName, taxonRank, estimatedTotalCount)

head(counts)

counts |>
  count(taxonRank, wt = estimatedTotalCount, sort = TRUE)

sum(counts$estimatedTotalCount)


n_distinct(counts$scientificName)

counts |>
  count(sampleID, scientificName) |>
  filter(n > 1) |>
  nrow()

taxon_counts <- counts |>
  group_by(sampleID, scientificName) |>
  summarise(count = sum(estimatedTotalCount), .groups = "drop")

nrow(taxon_counts)
#> [1] 4300

sum(taxon_counts$count)
#> [1] 61008

visit_area <- field |>
  group_by(siteID, bout) |>
  summarise(area = sum(benthicArea), .groups = "drop")

visit_area |> head(4)

density_long <- taxon_counts |>
  left_join(field, by = "sampleID") |>
  group_by(siteID, bout, scientificName) |>
  summarise(count = sum(count), .groups = "drop") |>
  left_join(visit_area, by = c("siteID", "bout")) |>
  mutate(density = count / area)

head(density_long)

wide <- density_long |>
  select(siteID, bout, scientificName, density) |>
  pivot_wider(names_from = scientificName, values_from = density, values_fill = 0)

dim(wide)
#> [1]  18 380

comm <- wide |>
  select(-siteID, -bout) |>
  as.data.frame()

rownames(comm) <- paste(wide$siteID, wide$bout, sep = "_")

comm[1:4, 1:4]
#>             Ablabesmyia sp. Acerpenna sp. Aeolosoma sp. Agapetus sp.
#> HOPB_fall          2.070393    1414.07867      10.35197     4.140787
#> HOPB_spring        0.000000       6.21118       0.00000    31.055901
#> HOPB_summer        0.000000       0.00000       0.00000     0.000000
#> LECO_fall          0.000000       0.00000       0.00000     0.000000

range(rowSums(comm))
#> [1]  1579.71 28041.41

sum(colSums(comm) == 0)
#> [1] 0

set.seed(42)
nmds <- metaMDS(comm, distance = "bray", k = 2, trymax = 100, trace = 0)
nmds

saveRDS(comm, "data/processed/macroinvertebrate_community.rds")
saveRDS(wide[, c("siteID", "bout")], "data/processed/macroinvertebrate_labels.rds")
saveRDS(nmds, "data/processed/macroinvertebrate_nmds.rds") 

setwd("/Users/dca5269/Desktop/neon-streams")
list.files()
