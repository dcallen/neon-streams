setwd("/Users/dca5269/Desktop/neon-data")
getwd()

install.packages("neonUtilities")
library(tidyverse)
library(neonUtilities)
packageVersion("neonUtilities")

file.edit("~/.Renviron")

token <- Sys.getenv("NEON_TOKEN")

inv_test <- loadByProduct(
  dpID = "DP1.20120.001",
  site = "HOPB",
  startdate = "2024-01",
  enddate = "2024-12",
  token = Sys.getenv("NEON_TOKEN")
)

class(inv_test)
length(inv_test)
names(inv_test)
head(inv_test$inv_fieldData)

token <- "eyJhbGciOiJFUzI1NiIsInR5cCI6IkpXVCJ9.eyJpc3MiOiJodHRwczovL2RhdGEubmVvbnNjaWVuY2Uub3JnLyIsImF1ZCI6Imh0dHBzOi8vZGF0YS5uZW9uc2NpZW5jZS5vcmcvYXBpL3YwLyIsImlhdCI6MTc5NDg0MDExMCwiZXhwIjoxODI2Mzc2MTEwLCJzdWIiOiJkY2E1MjY5QHBzdS5lZHUiLCJlbWFpbCI6ImRjYTUyNjlAcHN1LmVkdSIsInNjb3BlIjoicmF0ZTpwdWJsaWMifQ.YEouGaQhPwaOjVcPfas_8bOy9rToOZFokyTQIq6jhd200bFJ_jbdp5i3xFv3SSFgapxSvn5zuwaDyi-feGeaEQ"

sites <- c("HOPB", "LEWI", "POSE", "WALK", "LECO", "MAYF")

plan <- tribble(
  ~name,                 ~dpID,           ~package,   ~timeIndex, ~provisional,
  "macroinvertebrates",  "DP1.20120.001", "basic",    "all",      FALSE,
  "fish",                "DP1.20107.001", "basic",    "all",      FALSE,
  "microbe_abundance",   "DP1.20277.001", "basic",    "all",      FALSE,
  "microbe_taxonomy",    "DP1.20086.002", "expanded", "all",      FALSE,
  "par",                 "DP1.20042.001", "basic",    "30",       FALSE,
  "habitat",             "DP1.20001.001", "basic",    "all",      TRUE,
  "riparian_cover",      "DP1.20191.001", "basic",    "all",      FALSE,
  "sediment",            "DP1.20194.001", "basic",    "all",      FALSE,
  "water_temperature",   "DP1.20053.001", "basic",    "30",       FALSE,
  "discharge",           "DP4.00130.001", "basic",    "15",       TRUE
)

getwd()

neon_dir <- "raw"
neon_dir

dir.create(neon_dir, recursive = TRUE, showWarnings = FALSE)

neon_data <- list()

for (i in seq_len(nrow(plan))) {
  product_name <- plan$name[i]
  file_path <- file.path(neon_dir, paste0(product_name, ".rds"))
  
  if (file.exists(file_path)) {
    print(paste(product_name, "was already downloaded"))
    neon_data[[product_name]] <- readRDS(file_path)
    next
  }
  
  print(paste("Downloading", product_name))
  downloaded <- try(
    loadByProduct(
      dpID = plan$dpID[i],
      site = sites,
      startdate = "2024-01",
      enddate = "2024-12",
      package = plan$package[i],
      timeIndex = plan$timeIndex[i],
      include.provisional = plan$provisional[i],
      check.size = FALSE,
      token = Sys.getenv("NEON_TOKEN")
    ),
    silent = TRUE
  )
  
  if (inherits(downloaded, "try-error")) {
    print(paste("Could not download", product_name))
    cat(downloaded)
  } else if (is.null(downloaded)) {
    print(paste("No data came back for", product_name))
  } else {
    neon_data[[product_name]] <- downloaded
    saveRDS(downloaded, file_path)
  }
}

setdiff(plan$name, names(neon_data))

for(product_name in names(neon_data)) {
  for(table_name in names(neon_data[[product_name]])) {
    one_table <- neon_data[[product_name]][[table_name]]
    
    if (is.data.frame(one_table ) && "siteID" %in% names(one_table)) {
      sites_found <- paste(sort(unique(one_table$siteID)), collapse = " ")
      print(paste(product_name, table_name, ":", sites_found))
    }
  }
}
