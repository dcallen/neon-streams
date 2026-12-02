library(tidyverse)
library(vegan)

microbes <- readRDS("data/raw/microbe_taxonomy.rds")
names(microbes)
#>  [1] "categoricalCodes_20086"           "citation_20086_RELEASE-2026"
#>  [3] "issueLog_20086"                   "mct_benthicPerSampleTaxonomy_16S"
#>  [5] "mct_benthicPerSampleTaxonomy_ITS" "mct_benthicSampleMetadata_16S"
#>  [7] "mct_benthicSampleMetadata_ITS"    "mct_taxonTableLabSummary"
#>  [9] "readme_20086"                     "validation_20086"
#> [11] "variables_20086"

tax <- microbes$mct_benthicPerSampleTaxonomy_16S
meta <- microbes$mct_benthicSampleMetadata_16S

dim(tax)
#> [1] 259624     24

dim(meta)
#> [1] 111  29

tax %>%
  select(dnaSampleID, domain, genus, individualCount) %>%
  head(4)
#>                        dnaSampleID   domain          genus individualCount
#> 1 HOPB.20240429.EPILITHON.1.DNA-DNA1 Bacteria Bradyrhizobium            1513
#> 2 HOPB.20240429.EPILITHON.1.DNA-DNA1 Bacteria    Limnoglobus             108
#> 3 HOPB.20240429.EPILITHON.1.DNA-DNA1 Bacteria    Asprobacter              46
#> 4 HOPB.20240429.EPILITHON.1.DNA-DNA1 Bacteria   Dysgonomonas               6

microbes_ba <- tax %>%
  filter(domain %in% c("Bacteria", "Archaea"))

nrow(microbes_ba)
#> [1] 259377

samples <- meta %>%
  mutate(month = as.integer(format(as.Date(collectDate), "%m")),
         bout = case_when(month %in% c(3, 4) ~ "spring",
                          month == 7 ~ "summer",
                          month %in% c(9, 10) ~ "fall")) %>%
  select(dnaSampleID, siteID, bout)

sum(is.na(samples$bout))
#> [1] 0

samples %>%
  count(siteID, bout) %>%
  pivot_wider(names_from = bout, values_from = n)
#> # A tibble: 6 x 4
#>   siteID  fall spring summer
#>   <chr>  <int>  <int>  <int>
#> 1 HOPB       3      8      8
#> 2 LECO       3      8      7
#> 3 LEWI       5      7      7
#> 4 MAYF       3      8      8
#> 5 POSE       3      8      9
#> 6 WALK      NA      8      8

genus_counts <- microbes_ba %>%
  group_by(dnaSampleID, genus) %>%
  summarise(reads = sum(individualCount), .groups = "drop")

sample_prop <- genus_counts %>%
  group_by(dnaSampleID) %>%
  mutate(prop = reads / sum(reads)) %>%
  ungroup()

sample_prop %>%
  group_by(dnaSampleID) %>%
  summarise(total = sum(prop)) %>%
  pull(total) %>%
  range()
#> [1] 1 1

sample_prop %>%
  arrange(dnaSampleID, desc(prop)) %>%
  head(3)
#> # A tibble: 3 x 4
#>   dnaSampleID                      genus           reads   prop
#>   <chr>                            <chr>           <int>  <dbl>
#> 1 HOPB.20240429.EPILITHON.1.DNA-DNA1 Dulcicalothrix  16159 0.0624
#> 2 HOPB.20240429.EPILITHON.1.DNA-DNA1 Romeriopsis     15820 0.0611
#> 3 HOPB.20240429.EPILITHON.1.DNA-DNA1 Hyphomicrobium  12799 0.0495

n_per_visit <- samples %>%
  count(siteID, bout, name = "n_samples")

visit_prop <- sample_prop %>%
  left_join(samples, by = "dnaSampleID") %>%
  group_by(siteID, bout, genus) %>%
  summarise(total = sum(prop), .groups = "drop") %>%
  left_join(n_per_visit, by = c("siteID", "bout")) %>%
  mutate(mean_prop = total / n_samples)

head(visit_prop, 3)
#> # A tibble: 3 x 6
#>   siteID bout  genus                    total n_samples  mean_prop
#>   <chr>  <chr> <chr>                    <dbl>     <int>      <dbl>
#> 1 HOPB   fall  Abditibacterium     0.000150          3 0.0000500
#> 2 HOPB   fall  Acanthopleuribacter 0.0000917         3 0.0000306
#> 3 HOPB   fall  Acerihabitans       0.0000227         3 0.00000757
#> 

wide <- visit_prop %>%
  select(siteID, bout, genus, mean_prop) %>%
  pivot_wider(names_from = genus, values_from = mean_prop, values_fill = 0)

dim(wide)
#> [1]   17 2079

comm <- wide %>%
  select(-siteID, -bout) %>%
  as.data.frame()

rownames(comm) <- paste(wide$siteID, wide$bout, sep = "_")

range(rowSums(comm))
#> [1] 1 1

sum(colSums(comm) == 0)
#> [1] 0

set.seed(42)
nmds <- metaMDS(comm, distance = "bray", k = 2, trymax = 100, trace = 0)
nmds
stressplot(nmds)

scores_df <- as.data.frame(scores(nmds, display = "sites")) %>%
  mutate(site = wide$siteID, bout = wide$bout)

p_mic <- ggplot(scores_df, aes(x = NMDS1, y = NMDS2, color = site, shape = bout)) +
  geom_point(size = 3) +
  coord_equal() +
  theme_bw()

p_mic

saveRDS(comm, "data/processed/microbe_community.rds")
saveRDS(wide[, c("siteID", "bout")], "data/processed/microbe_labels.rds")
saveRDS(nmds, "data/processed/microbe_nmds.rds")

ggsave("output/figures/microbe-nmds.png", p_mic, width = 6, height = 5, dpi = 300)
