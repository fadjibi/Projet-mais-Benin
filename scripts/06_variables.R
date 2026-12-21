# =============================================================================
# 06_variables.R  —  Variables enrichies par cellule et par année
#
# Entrées : data/processed/panel.csv       (cellules, années, rendements, I1-I3)
#           data/processed/rain_daily.csv
#           data/processed/temp_daily.csv  (facultatif, créé par 05_temperatures.R)
# Sortie  : data/processed/features.csv
#
# Ici, on ne calcule QUE des variables météo connues à la fin de la saison,
# plus le rendement brut. Tout ce qui dépend des autres années (tendance,
# anomalies, pertes passées) est calculé dans 07, à l'intérieur de la
# validation, pour éviter toute fuite d'information.
# =============================================================================

library(dplyr)
library(readr)
library(tidyr)

panel <- read_csv("data/processed/panel.csv", show_col_types = FALSE) |>
  select(cell_id, lon, lat, year, yield, I1, I2, I3)

pluie <- read_csv("data/processed/rain_daily.csv", show_col_types = FALSE) |>
  filter(cell_id %in% panel$cell_id) |>
  mutate(year = as.integer(format(date, "%Y")),
         mois = as.integer(format(date, "%m")),
         jour = as.integer(format(date, "%d")),
         doy  = as.integer(format(date, "%j"))) |>
  filter(year %in% panel$year) |>
  arrange(cell_id, date)

# --- Début et fin de saison --------------------------------------------------
# Début (définition agronomique classique en Afrique de l'Ouest) : premier jour
# après le 1er mai où la pluie cumulée sur 3 jours atteint 20 mm, sans
# séquence sèche de plus de 7 jours dans les 30 jours suivants.
debut_saison <- function(doy, pluie_mm) {
  cumul3 <- stats::filter(pluie_mm, rep(1, 3), sides = 1)
  for (i in which(doy >= 121 & doy <= 243 & cumul3 >= 20)) {
    suite <- pluie_mm[(i + 1):min(i + 30, length(pluie_mm))]
    s <- rle(suite < 1)
    if (!any(s$values & s$lengths > 7)) return(doy[i])
  }
  NA_integer_
}
# Fin : dernier jour entre le 1er septembre et le 30 novembre avec au moins 10 mm.
fin_saison <- function(doy, pluie_mm) {
  j <- doy[doy >= 244 & doy <= 334 & pluie_mm >= 10]
  if (length(j)) max(j) else 244L
}
plus_longue_suite <- function(x) {
  s <- rle(x); if (any(s$values)) max(s$lengths[s$values]) else 0L
}

saison <- pluie |>
  group_by(cell_id, year) |>
  summarise(
    debut     = debut_saison(doy, rain_mm),
    fin       = fin_saison(doy, rain_mm),
    jours_pluie_js = sum(rain_mm >= 1 & mois %in% 6:9),
    max_5j    = max(stats::filter(rain_mm[mois %in% 5:10], rep(1, 5), sides = 1),
                    na.rm = TRUE),
    sec_max_flo = plus_longue_suite(rain_mm[(mois == 7 & jour >= 15) |
                                            (mois == 8 & jour <= 15)] < 1),
    .groups = "drop") |>
  mutate(debut  = ifelse(is.na(debut), 243L, debut),   # pas de démarrage net = très tardif
         duree  = fin - debut)

# --- Pluie mensuelle (mai-octobre) et décadaire (juin-septembre) -------------
mensuel <- pluie |>
  filter(mois %in% 5:10) |>
  group_by(cell_id, year, mois) |>
  summarise(p = sum(rain_mm), .groups = "drop") |>
  pivot_wider(names_from = mois, values_from = p, names_prefix = "p_mois_")

decadaire <- pluie |>
  filter(mois %in% 6:9) |>
  mutate(dec = (mois - 6) * 3 + pmin(2, (jour - 1) %/% 10) + 1) |>
  group_by(cell_id, year, dec) |>
  summarise(p = sum(rain_mm), .groups = "drop") |>
  pivot_wider(names_from = dec, values_from = p, names_prefix = "p_dec_")

features <- panel |>
  left_join(saison,    by = c("cell_id", "year")) |>
  left_join(mensuel,   by = c("cell_id", "year")) |>
  left_join(decadaire, by = c("cell_id", "year"))

# --- Températures (si 05 a été lancé) ----------------------------------------
if (file.exists("data/processed/temp_daily.csv")) {
  temp <- read_csv("data/processed/temp_daily.csv", show_col_types = FALSE) |>
    mutate(year = as.integer(format(date, "%Y")),
           mois = as.integer(format(date, "%m")),
           jour = as.integer(format(date, "%d"))) |>
    filter(mois %in% 6:9) |>
    group_by(cell_id, year) |>
    summarise(
      tmax_js   = mean(tmax, na.rm = TRUE),
      tmin_js   = mean(tmin, na.rm = TRUE),
      tmax_flo  = mean(tmax[(mois == 7 & jour >= 15) | (mois == 8 & jour <= 15)],
                       na.rm = TRUE),
      jours_35  = sum(tmax > 35, na.rm = TRUE),
      .groups = "drop")
  features <- left_join(features, temp, by = c("cell_id", "year"))
  cat("Températures ajoutées.\n")
} else {
  cat("Pas de temp_daily.csv : on continue sans température",
      "(lance 05_temperatures.R pour les ajouter).\n")
}

write_csv(features, "data/processed/features.csv")
cat("features.csv :", nrow(features), "lignes,", ncol(features), "colonnes\n")
cat("Valeurs manquantes :", sum(is.na(features)), "\n")
