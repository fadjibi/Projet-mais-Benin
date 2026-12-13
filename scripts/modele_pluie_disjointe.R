# =============================================================================
# modele_pluie_disjointe.R
# Remplace (total_s, flowering_s) par deux pluies qui ne se recouvrent pas :
#   - rain_flowering       : juillet + août           (floraison)
#   - rain_hors_floraison  : mai + juin + sept + oct  (hors floraison)
# puis réajuste le modèle mixte et compare avec l'ancien.
#
# Prérequis : le tableau `donnees` (cell_id, year, perte, rain_total,
# rain_flowering, dry_spell_max) doit déjà être en mémoire, comme quand tu as
# ajusté `modele_mixte`. Le script lit seulement la pluie journalière.
# =============================================================================

library(dplyr)
library(readr)
library(lme4)

if (!exists("donnees")) {
  stop("Lance d'abord ton code qui construit `donnees`, puis ce script.")
}

# --- 1. Pluie hors floraison, par cellule et par année ----------------------
pluie <- read_csv("data/processed/rain_daily.csv", show_col_types = FALSE)

hors_flo <- pluie |>
  mutate(year = as.integer(format(date, "%Y")),
         mois = as.integer(format(date, "%m"))) |>
  filter(mois %in% c(5, 6, 9, 10)) |>
  group_by(cell_id, year) |>
  summarise(rain_hors_floraison = sum(rain_mm, na.rm = TRUE), .groups = "drop")

donnees <- donnees |>
  select(-any_of("rain_hors_floraison")) |>
  left_join(hors_flo, by = c("cell_id", "year"))

# --- 2. Vérification : floraison + hors floraison doit redonner le total -----
ecart_max <- max(abs(donnees$rain_flowering + donnees$rain_hors_floraison -
                     donnees$rain_total), na.rm = TRUE)
cat("Écart max entre (floraison + hors floraison) et total :",
    round(ecart_max, 3), "mm\n")
if (ecart_max > 1) {
  warning("Le total ne vaut pas floraison + hors floraison : ",
          "vérifie les mois utilisés pour rain_total et rain_flowering.")
}

# --- 3. Standardisation ------------------------------------------------------
donnees <- donnees |>
  mutate(total_s     = as.numeric(scale(rain_total)),
         flowering_s = as.numeric(scale(rain_flowering)),
         hors_s      = as.numeric(scale(rain_hors_floraison)),
         dry_s       = as.numeric(scale(dry_spell_max)))

cat("\nCorrélation entre les variables explicatives :\n")
cat("  total / floraison          :",
    round(cor(donnees$rain_total, donnees$rain_flowering), 2), "\n")
cat("  hors floraison / floraison :",
    round(cor(donnees$rain_hors_floraison, donnees$rain_flowering), 2), "\n")

# --- 4. Les deux modèles -----------------------------------------------------
modele_ancien <- glmer(perte ~ total_s + flowering_s + dry_s + (1 | year),
                       family = binomial, data = donnees)

modele_disjoint <- glmer(perte ~ flowering_s + hors_s + dry_s + (1 | year),
                         family = binomial, data = donnees)

# --- 5. Comparaison ----------------------------------------------------------
cat("\n=== AIC et log-vraisemblance ===\n")
print(data.frame(modele = c("total + floraison", "floraison + hors floraison"),
                 AIC    = c(AIC(modele_ancien), AIC(modele_disjoint)),
                 logLik = c(logLik(modele_ancien), logLik(modele_disjoint))))

cat("\n=== Nouveau modèle ===\n")
print(summary(modele_disjoint))

cat("\n=== Odds ratios (pour +1 écart-type) avec IC 95 % (Wald) ===\n")
ic <- confint(modele_disjoint, parm = "beta_", method = "Wald")
print(round(exp(cbind(OR = fixef(modele_disjoint), ic)), 3))

cat("\n=== Corrélation des effets fixes ===\n")
cat("Ancien modèle :\n");  print(round(cov2cor(as.matrix(vcov(modele_ancien))), 2))
cat("Nouveau modèle :\n"); print(round(cov2cor(as.matrix(vcov(modele_disjoint))), 2))

# --- 6. Effet par 100 mm (plus parlant que par écart-type) -------------------
par_100mm <- c(
  floraison      = fixef(modele_disjoint)[["flowering_s"]] /
                   sd(donnees$rain_flowering) * 100,
  hors_floraison = fixef(modele_disjoint)[["hors_s"]] /
                   sd(donnees$rain_hors_floraison) * 100)
cat("\n=== Odds ratio pour +100 mm de pluie ===\n")
print(round(exp(par_100mm), 3))
