# =============================================================================
# 01_download_and_clip.R — Semaine 1 : les données
# Projet : Predicting maize yield losses in Benin from satellite rainfall
#          (plan version courte, environ 25 h)
#
# Les données couvrent tout le Bénin ; la sélection de la zone nord
# (latitude > 9° N) et de la saison juin-septembre se fait en semaine 2.
#
# Ce script produit :
#   data/processed/yields.csv      (cell_id, lon, lat, year, yield en t/ha)
#   data/processed/rain_daily.csv  (cell_id, date, rain_mm)
#   figures/fig_controle_rendement_moyen.png
#   figures/fig_controle_pluie_annuelle.png
#
# À lancer depuis la racine du dépôt :
#   source("scripts/01_download_and_clip.R")
#
# Avant de lancer : télécharger GDHY à la main (étape 2) et vérifier le dossier.
# =============================================================================

# ---- 0. Packages et réglages -------------------------------------------------
pkgs <- c("terra", "sf", "geodata", "dplyr", "tidyr", "readr", "ggplot2")
manquants <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(manquants) > 0) install.packages(manquants)

library(terra)
library(sf)
library(geodata)
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)

options(timeout = 3600)          # les téléchargements CHIRPS peuvent être longs

annees     <- 1981:2016           # période commune GDHY / CHIRPS
min_annees <- 30                  # une cellule est gardée si >= 30 ans de rendement
bbox       <- ext(0.5, 4.0, 6.0, 12.5)   # rectangle du Bénin, aligné sur la grille 0,5°

for (d in c("data/raw/gadm", "data/raw/gdhy", "data/raw/chirps",
            "data/processed", "figures")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# ---- 1. Frontières GADM (pays et départements) ------------------------------
ben0 <- gadm("BEN", level = 0, path = "data/raw/gadm")
ben1 <- gadm("BEN", level = 1, path = "data/raw/gadm")

# ---- 2. Rendements de maïs GDHY ---------------------------------------------
# À FAIRE À LA MAIN AVANT DE LANCER :
#   1. Ouvrir https://doi.org/10.1594/PANGAEA.909132
#   2. Télécharger l'archive, la décompresser.
#   3. Copier les fichiers annuels du MAÏS (un fichier .nc4 par année)
#      dans data/raw/gdhy/maize/
# Si les noms de fichiers ou le dossier diffèrent, adapter les deux lignes ci-dessous.
dossier_gdhy  <- "data/raw/gdhy/maize"
fichiers_gdhy <- list.files(dossier_gdhy, pattern = "\\.nc4?$", full.names = TRUE)
stopifnot("Aucun fichier GDHY trouvé : vérifier dossier_gdhy" = length(fichiers_gdhy) > 0)

# L'année est lue dans le nom du fichier (ex. yield_1981.nc4)
annee_fichier <- as.integer(sub(".*((19|20)[0-9]{2}).*", "\\1", basename(fichiers_gdhy)))
garder        <- annee_fichier %in% annees
fichiers_gdhy <- fichiers_gdhy[garder]
annee_fichier <- annee_fichier[garder]
ordre         <- order(annee_fichier)
fichiers_gdhy <- fichiers_gdhy[ordre]
annee_fichier <- annee_fichier[ordre]

lire_gdhy <- function(f) {
  r <- rast(f)
  if (nlyr(r) > 1) r <- r[[1]]           # une seule couche : le rendement
  if (xmax(r) > 180) r <- rotate(r)      # longitudes 0-360 -> -180/180
  r <- crop(r, bbox)
  ifel(r < 0 | r > 30, NA, r)            # valeurs manquantes codées -9999 ou aberrantes
}

gdhy <- rast(lapply(fichiers_gdhy, lire_gdhy))
names(gdhy) <- annee_fichier
gdhy <- mask(gdhy, ben0, touches = TRUE)   # cellules qui touchent le Bénin

rendements <- as.data.frame(gdhy, xy = TRUE, cells = TRUE, na.rm = FALSE) |>
  pivot_longer(-c(cell, x, y), names_to = "year", values_to = "yield") |>
  rename(cell_id = cell, lon = x, lat = y) |>
  mutate(year = as.integer(year))

cellules_ok <- rendements |>
  group_by(cell_id) |>
  summarise(n_annees = sum(!is.na(yield)), .groups = "drop") |>
  filter(n_annees >= min_annees) |>
  pull(cell_id)

rendements <- rendements |> filter(cell_id %in% cellules_ok)
write_csv(rendements, "data/processed/yields.csv")
cat("Cellules retenues :", length(cellules_ok), "\n")   # à noter dans journal.md

# ---- 3. Pluie journalière CHIRPS --------------------------------------------
# Fichiers mondiaux annuels à 0,25° : chacun est lourd, donc on le découpe
# tout de suite sur le Bénin et on supprime l'original.
# Le script reprend là où il s'est arrêté si la connexion coupe.
url_base <- "https://data.chc.ucsb.edu/products/CHIRPS/v2.0//global_daily/netcdf/p25/"
modele   <- gdhy[[1]]                      # grille 0,5° de GDHY

for (a in annees) {
  sortie <- sprintf("data/raw/chirps/chirps_benin_%d.tif", a)
  if (file.exists(sortie)) next
  url <- sprintf("%schirps-v2.0.%d.days_p25.nc", url_base, a)
  tmp <- tempfile(fileext = ".nc")
  cat("Téléchargement", a, "...\n")
  ok <- tryCatch({ download.file(url, tmp, mode = "wb", quiet = TRUE); TRUE },
                 error = function(e) { message("Échec ", a, " : ", conditionMessage(e)); FALSE })
  if (!ok) next
  r <- crop(rast(tmp), bbox)
  r <- ifel(r < 0, NA, r)
  dates <- time(r)
  if (is.null(dates) || all(is.na(dates))) {
    dates <- seq(as.Date(sprintf("%d-01-01", a)), by = "day", length.out = nlyr(r))
  }
  names(r) <- as.character(as.Date(dates))
  writeRaster(r, sortie, overwrite = TRUE)
  unlink(tmp)
}

manquantes <- annees[!file.exists(sprintf("data/raw/chirps/chirps_benin_%d.tif", annees))]
if (length(manquantes) > 0) {
  stop("Années CHIRPS manquantes : ", paste(manquantes, collapse = ", "),
       ". Relancer le script pour reprendre le téléchargement.")
}

# Mettre la pluie sur la grille 0,5° de GDHY (moyenne des pixels 0,25°)
pluie_cellule <- function(a) {
  r   <- rast(sprintf("data/raw/chirps/chirps_benin_%d.tif", a))
  r05 <- resample(r, modele, method = "average")
  names(r05) <- names(r)
  as.data.frame(r05, cells = TRUE, na.rm = FALSE) |>
    filter(cell %in% cellules_ok) |>
    pivot_longer(-cell, names_to = "date", values_to = "rain_mm") |>
    rename(cell_id = cell) |>
    mutate(date = as.Date(date))
}

pluie <- bind_rows(lapply(annees, pluie_cellule))
write_csv(pluie, "data/processed/rain_daily.csv")

# ---- 4. Figures de contrôle --------------------------------------------------
ben1_sf <- st_as_sf(ben1)

carte <- rendements |>
  group_by(cell_id, lon, lat) |>
  summarise(rendement_moyen = mean(yield, na.rm = TRUE), .groups = "drop")

g1 <- ggplot() +
  geom_tile(data = carte, aes(lon, lat, fill = rendement_moyen)) +
  geom_sf(data = ben1_sf, fill = NA, colour = "grey30", linewidth = 0.3) +
  scale_fill_viridis_c(name = "t/ha") +
  coord_sf() +
  labs(title = "Rendement moyen du maïs par cellule (GDHY, 1981-2016)",
       x = NULL, y = NULL) +
  theme_minimal()
ggsave("figures/fig_controle_rendement_moyen.png", g1, width = 5, height = 7, dpi = 200)

serie <- pluie |>
  mutate(year = as.integer(format(date, "%Y"))) |>
  group_by(cell_id, year) |>
  summarise(cumul = sum(rain_mm, na.rm = TRUE), .groups = "drop") |>
  group_by(year) |>
  summarise(cumul_moyen = mean(cumul), .groups = "drop")

g2 <- ggplot(serie, aes(year, cumul_moyen)) +
  geom_line() + geom_point(size = 1) +
  labs(title = "Cumul annuel de pluie moyen sur les cellules retenues (CHIRPS)",
       x = NULL, y = "mm / an") +
  theme_minimal()
ggsave("figures/fig_controle_pluie_annuelle.png", g2, width = 7, height = 4, dpi = 200)

# ---- 5. Contrôles à noter dans le journal ------------------------------------
cat("\n--- Contrôles ---\n")
cat("Cellules retenues        :", length(cellules_ok), "\n")
cat("Rendement : NA           :", sum(is.na(rendements$yield)), "sur", nrow(rendements), "\n")
cat("Pluie : NA               :", sum(is.na(pluie$rain_mm)), "sur", nrow(pluie), "\n")
cat("Pluie : jours par an     :", paste(range(table(format(pluie$date, "%Y")) /
                                         length(cellules_ok)), collapse = " à "), "\n")
cat("Cumul annuel moyen (mm)  :", round(mean(serie$cumul_moyen)), "\n")
