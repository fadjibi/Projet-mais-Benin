# =============================================================================
# outils_ml.R  —  Fonctions communes à 07 et 09 (chargé avec source())
# =============================================================================

# Variables météo brutes = tout sauf les identifiants
variables_meteo <- function(f) setdiff(names(f), c("cell_id", "lon", "lat", "year", "yield"))
# -----------------------------------------------------------------------------
# Préparation d'un pli : tout est calculé SANS l'année a
# (a = NA : on utilise toutes les années, seulement pour l'importance finale)
# -----------------------------------------------------------------------------
preparer_pli <- function(f, a) {
  meteo  <- variables_meteo(f)
  hors_a <- if (is.na(a)) rep(TRUE, nrow(f)) else f$year != a

  # 1. Tendance par cellule, r et perte
  f$appr <- hors_a
  d <- f |>
    group_by(cell_id) |>
    mutate(y_chapeau = {
             b <- coef(lm(yield[appr] ~ year[appr]))
             b[1] + b[2] * year },
           r     = (yield - y_chapeau) / y_chapeau,
           perte = as.integer(r < -0.10)) |>
    # 2. Historique de la cellule (année précédente ; 0 = année normale si absente)
    mutate(precedente = lag(year) == year - 1,
           r_prec     = ifelse(precedente %in% TRUE, lag(r), 0),
           perte_prec = ifelse(precedente %in% TRUE, lag(perte), 0)) |>
    # 3. Anomalies par rapport au climat de la cellule (années d'apprentissage)
    mutate(across(all_of(meteo), ~ {
             m <- mean(.x[appr], na.rm = TRUE); s <- sd(.x[appr], na.rm = TRUE)
             if (is.na(s) || s == 0) s <- 1
             (.x - m) / s }, .names = "z_{.col}")) |>
    ungroup()

  # 4. Signal national de l'année : moyenne des anomalies sur toutes les cellules
  #    (connu à la fin de la saison, ne dépend d'aucune perte)
  nat <- intersect(c("I1", "I2", "I3", "debut", "duree", "tmax_js", "jours_35"), meteo)
  d <- d |>
    group_by(year) |>
    mutate(across(all_of(paste0("z_", nat)), ~ mean(.x, na.rm = TRUE),
                  .names = "nat_{.col}")) |>
    ungroup() |>
    select(-appr, -precedente)

  # Valeurs manquantes restantes (rares) : 0 = valeur moyenne
  d |> mutate(across(starts_with(c("z_", "nat_")), ~ ifelse(is.na(.x), 0, .x)))
}

variables_ml <- function(d) {
  c("lon", "lat", "r_prec", "perte_prec",
    grep("^(z_|nat_)", names(d), value = TRUE))
}

# Seuil d'alerte : même proportion d'alertes que la fréquence des pertes
seuil_alerte <- function(score_appr, perte_appr) quantile(score_appr, 1 - mean(perte_appr))

# Risque de base : % de pertes non détectées à taux de fausses alertes fixé
risque_base <- function(y, s, fa = 0.20) {
  seuil <- quantile(s[y == 0], 1 - fa)
  100 * mean(s[y == 1] <= seuil)
}
