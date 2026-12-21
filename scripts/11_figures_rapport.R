# =============================================================================
# 11_figures_rapport.R  —  Figures 1 et 2 du rapport
#
# Fig. 1 : carte des 39 cellules étudiées (au-dessus de 9° N), colorées par
#          leur fréquence d'années de perte (1982-2016).
# Fig. 2 : schéma de la validation « une année retirée à la fois ».
#
# Entrées : data/processed/panel.csv, frontières GADM (déjà téléchargées par
#           01_download_and_clip.R dans data/raw/gadm, réutilisées sans Internet)
# Sorties : figures/fig1_carte_cellules.png, figures/fig2_validation_loyo.png
# =============================================================================

library(dplyr)
library(readr)
library(ggplot2)
library(sf)
library(geodata)

dir.create("figures", showWarnings = FALSE)

# --- Fig. 1 : carte ------------------------------------------------------------
panel <- read_csv("data/processed/panel.csv", show_col_types = FALSE)
cellules <- panel |>
  group_by(cell_id, lon, lat) |>
  summarise(freq_perte = mean(perte), .groups = "drop")

ben1 <- st_make_valid(st_as_sf(gadm("BEN", level = 1, path = "data/raw/gadm")))

# Contour du pays : union des départements, sans les « trous » internes
# (lacs, bras de rivière) qui dessinaient des pointillés à l'intérieur.
morceaux <- st_cast(st_union(ben1), "POLYGON")
morceaux <- morceaux[as.numeric(st_area(morceaux)) > 1e7]          # > 10 km²
ben0 <- st_sfc(lapply(morceaux, function(p) st_polygon(list(p[[1]]))), crs = st_crs(ben1))

# Échelle : valeur minimale et maximale affichées
pc <- 100 * range(cellules$freq_perte)
dizaines <- seq(ceiling(pc[1] / 10) * 10, floor(pc[2] / 10) * 10, 10)
dizaines <- dizaines[dizaines - pc[1] > 3 & pc[2] - dizaines > 3]   # évite les chevauchements
graduations <- sort(c(ceiling(pc[1]), dizaines, floor(pc[2])))

fig1 <- ggplot() +
  geom_sf(data = ben1, fill = "grey96", colour = "grey80", linewidth = 0.2) +
  geom_tile(data = cellules, aes(lon, lat, fill = 100 * freq_perte),
            width = 0.5, height = 0.5, colour = "white", linewidth = 0.3, alpha = 0.9) +
  geom_sf(data = ben0, fill = NA, colour = "grey30", linewidth = 0.5) +
  geom_hline(yintercept = 9, linetype = "dashed", colour = "grey40") +
  annotate("text", x = 0.9, y = 9.12, label = "9° N", hjust = 0, size = 3, colour = "grey30") +
  scale_fill_gradient(low = "#fde0c5", high = "#b2182b", limits = pc,
                      breaks = graduations, name = "Années de perte\n(% de 1982-2016)") +
  coord_sf(xlim = c(0.7, 4), ylim = c(6.1, 12.6), expand = FALSE) +
  labs(x = NULL, y = NULL,
       caption = paste0(nrow(cellules), " cellules GDHY de 0,5° qui touchent le Bénin au-dessus de 9° N.\n",
                        "Une cellule en bordure couvre aussi une partie du pays voisin,\n",
                        "et son rendement GDHY porte sur toute la cellule.\n",
                        "Perte = rendement à plus de 10 % sous la tendance.")) +
  theme_minimal(base_size = 10) +
  theme(panel.grid = element_line(colour = "grey92"),
        plot.caption.position = "plot", plot.caption = element_text(hjust = 0))

ggsave("figures/fig1_carte_cellules.png", fig1, width = 4.8, height = 6.6, dpi = 300)

# --- Fig. 2 : schéma de la validation ----------------------------------------
annees <- 1982:2016
exemples <- c(1984, 1995, 2003, 2016)          # quelques plis pour illustrer
schema <- expand.grid(annee = annees, test = exemples) |>
  mutate(role = case_when(annee == test     ~ "Année testée",
                          annee == test + 1 ~ "Retirée (sa variable « année précédente » contient l'année testée)",
                          TRUE              ~ "Apprentissage (tendance, anomalies, réglages)"),
         pli = factor(paste("Pli : test", test), levels = rev(paste("Pli : test", exemples))))

fig2 <- ggplot(schema, aes(annee, pli, fill = role)) +
  geom_tile(colour = "white", linewidth = 0.6, height = 0.7) +
  scale_fill_manual(values = c("Année testée" = "#c0392b",
                               "Retirée (sa variable « année précédente » contient l'année testée)" = "grey75",
                               "Apprentissage (tendance, anomalies, réglages)" = "#2f6db5"),
                    name = NULL) +
  scale_x_continuous(breaks = seq(1982, 2016, 4), expand = c(0.01, 0)) +
  labs(x = NULL, y = NULL,
       title = "Validation : une année retirée à la fois (35 plis, 4 montrés)",
       subtitle = "Les 39 cellules de l'année testée sont prédites par un modèle qui ne l'a jamais vue") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom", legend.direction = "vertical",
        panel.grid = element_blank(), plot.title.position = "plot")

ggsave("figures/fig2_validation_loyo.png", fig2, width = 7.5, height = 3.4, dpi = 300)
cat("Figures : figures/fig1_carte_cellules.png, figures/fig2_validation_loyo.png\n")
