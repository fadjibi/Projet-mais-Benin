# =============================================================================
# 02_indices_pertes.R  —  Semaine 2 du plan : indices et pertes
#
# Entrées  : data/processed/yields.csv      (cell_id, lon, lat, year, yield)
#            data/processed/rain_daily.csv  (cell_id, date, rain_mm)
# Sorties  : data/processed/panel.csv       (une ligne par cellule et par année)
#            figures/r_vs_indices.png        (r en fonction de chaque indice)
#
# Définitions du plan :
#   - zone : centre et nord, latitude > 9° N (une seule saison des pluies)
#   - période : 1982-2016 (1981 écartée, voir plus bas)
#   - I1 = cumul de pluie de juin à septembre
#   - I2 = cumul pendant la floraison (15 juillet - 15 août)
#   - I3 = - (plus longue séquence sèche, jours de suite < 1 mm, juin-septembre)
#   - r  = (y - y_chapeau) / y_chapeau, tendance linéaire par cellule
#   - année de perte : r < -10 %
# =============================================================================

library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)

dir.create("figures", showWarnings = FALSE)

# --- 1. Rendements : zone > 9° N, tendance retirée par cellule ---------------
# On retire 1981 : cette année, les rendements GDHY de l'est du pays sont
# 1,8 à 2,6 fois plus hauts que la tendance (r jusqu'à +164 %), un artefact de
# la première année de la série. Période étudiée : 1982-2016.
rendements <- read_csv("data/processed/yields.csv", show_col_types = FALSE) |>
  filter(lat > 9, year >= 1982) |>
  group_by(cell_id) |>
  mutate(y_chapeau = fitted(lm(yield ~ year)),
         r         = (yield - y_chapeau) / y_chapeau,
         perte     = as.integer(r < -0.10)) |>
  ungroup()

# --- 2. Indices de pluie -----------------------------------------------------
# Plus longue suite de TRUE consécutifs dans un vecteur logique
plus_longue_suite <- function(x) {
  s <- rle(x)
  if (any(s$values)) max(s$lengths[s$values]) else 0L
}

indices <- read_csv("data/processed/rain_daily.csv", show_col_types = FALSE) |>
  filter(cell_id %in% unique(rendements$cell_id)) |>
  mutate(year = as.integer(format(date, "%Y")),
         mois = as.integer(format(date, "%m")),
         jour = as.integer(format(date, "%d"))) |>
  filter(mois %in% 6:9) |>                    # saison juin - septembre
  arrange(cell_id, date) |>
  group_by(cell_id, year) |>
  summarise(
    I1 = sum(rain_mm, na.rm = TRUE),
    I2 = sum(rain_mm[(mois == 7 & jour >= 15) | (mois == 8 & jour <= 15)],
             na.rm = TRUE),
    I3 = -plus_longue_suite(rain_mm < 1),
    .groups = "drop")

# --- 3. Panel ----------------------------------------------------------------
panel <- rendements |>
  inner_join(indices, by = c("cell_id", "year")) |>
  select(cell_id, lon, lat, year, yield, y_chapeau, r, perte, I1, I2, I3)

write_csv(panel, "data/processed/panel.csv")

cat("Cellules retenues (lat > 9° N) :", n_distinct(panel$cell_id), "\n")
cat("Années                          :", min(panel$year), "-", max(panel$year), "\n")
cat("Lignes du panel                 :", nrow(panel), "\n")
cat("Part d'années de perte          :", round(100 * mean(panel$perte), 1), "%\n\n")
print(summary(select(panel, r, I1, I2, I3)))

# --- 4. Figure : r en fonction de chaque indice ------------------------------
noms <- c(I1 = "I1 : cumul juin-septembre (mm)",
          I2 = "I2 : cumul 15 juil. - 15 août (mm)",
          I3 = "I3 : - plus longue séquence sèche (jours)")

fig <- panel |>
  pivot_longer(c(I1, I2, I3), names_to = "indice", values_to = "valeur") |>
  mutate(indice = noms[indice]) |>
  ggplot(aes(valeur, r)) +
  geom_point(aes(colour = factor(perte)), alpha = 0.4, size = 1) +
  geom_smooth(method = "loess", se = FALSE, colour = "black", linewidth = 0.7) +
  geom_hline(yintercept = -0.10, linetype = "dashed") +
  facet_wrap(~ indice, scales = "free_x") +
  scale_colour_manual(values = c("0" = "grey60", "1" = "firebrick"),
                      labels = c("Normale", "Perte"), name = NULL) +
  labs(x = NULL, y = "Écart relatif au rendement tendanciel (r)") +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave("figures/r_vs_indices.png", fig, width = 10, height = 4, dpi = 200)
cat("\nFigure enregistrée : figures/r_vs_indices.png\n")
