# =============================================================================
# 05_temperatures.R  —  Températures journalières par cellule (NASA POWER)
#
# Source : NASA POWER (https://power.larc.nasa.gov), gratuit et sans compte.
# Grille de 0,5°, comme GDHY : un appel par cellule (39 cellules).
# Variables : T2M_MAX et T2M_MIN (température à 2 m, °C).
#
# Entrée  : data/processed/panel.csv (pour la liste des cellules)
# Sortie  : data/processed/temp_daily.csv (cell_id, date, tmax, tmin)
#
# Chaque cellule est gardée dans data/raw/power/ : si la connexion coupe,
# relance simplement le script, il reprend là où il s'était arrêté.
# =============================================================================

library(dplyr)
library(readr)
library(jsonlite)

dir.create("data/raw/power", recursive = TRUE, showWarnings = FALSE)

cellules <- read_csv("data/processed/panel.csv", show_col_types = FALSE) |>
  distinct(cell_id, lon, lat)

telecharger_cellule <- function(id, lon, lat) {
  fichier <- sprintf("data/raw/power/cell_%03d.csv", id)
  if (file.exists(fichier)) return(invisible(fichier))

  url <- paste0(
    "https://power.larc.nasa.gov/api/temporal/daily/point",
    "?parameters=T2M_MAX,T2M_MIN&community=AG",
    "&longitude=", lon, "&latitude=", lat,
    "&start=19820101&end=20161231&format=JSON")

  rep <- fromJSON(url)
  p   <- rep$properties$parameter
  out <- tibble(cell_id = id,
                date    = as.Date(names(p$T2M_MAX), format = "%Y%m%d"),
                tmax    = unlist(p$T2M_MAX),
                tmin    = unlist(p$T2M_MIN)) |>
    mutate(across(c(tmax, tmin), ~ ifelse(.x <= -999, NA, .x)))

  write_csv(out, fichier)
  invisible(fichier)
}

for (i in seq_len(nrow(cellules))) {
  cat(sprintf("Cellule %d / %d (id %d)\n", i, nrow(cellules), cellules$cell_id[i]))
  tryCatch(
    telecharger_cellule(cellules$cell_id[i], cellules$lon[i], cellules$lat[i]),
    error = function(e) cat("  échec :", conditionMessage(e),
                            "-> relance le script plus tard\n"))
  Sys.sleep(1)   # politesse envers le serveur
}

fichiers <- list.files("data/raw/power", pattern = "^cell_.*\\.csv$", full.names = TRUE)
temp <- bind_rows(lapply(fichiers, read_csv, show_col_types = FALSE))
write_csv(temp, "data/processed/temp_daily.csv")

cat("\nCellules téléchargées :", n_distinct(temp$cell_id), "sur", nrow(cellules), "\n")
cat("Valeurs manquantes tmax :", sum(is.na(temp$tmax)), "\n")
print(summary(select(temp, tmax, tmin)))
