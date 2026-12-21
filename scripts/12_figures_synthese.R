# Figures de synthèse du rapport (fig. 4 et 6), à partir des chiffres définitifs de 07 et 10.
# À lancer depuis la racine du projet : source("scripts/12_figures_synthese.R")
library(ggplot2); library(dplyr)
d <- tribble(~vague, ~modele, ~est, ~lo, ~hi,
 "Vague exploratoire (IC 95 %)", "Elastic net", 0.041, -0.025, 0.105,
 "Vague exploratoire (IC 95 %)", "Logistique I1-I3", -0.037, -0.060, -0.014,
 "Vague exploratoire (IC 95 %)", "xgboost", -0.041, -0.127, 0.043,
 "Vague exploratoire (IC 95 %)", "Forêt aléatoire", -0.081, -0.191, 0.019,
 "Vague confirmatoire, définie à l'avance (IC 98,3 %)", "Ridge", 0.048, -0.034, 0.121,
 "Vague confirmatoire, définie à l'avance (IC 98,3 %)", "Mixte (effet cellule)", 0.043, -0.044, 0.123,
 "Vague confirmatoire, définie à l'avance (IC 98,3 %)", "xgboost monotone", 0.034, -0.058, 0.113) |>
 mutate(modele = factor(modele, rev(modele)),
        vague = factor(vague, unique(vague)))
g <- ggplot(d, aes(est, modele)) +
  geom_vline(xintercept = 0, colour = "grey40", linetype = "dashed") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25, colour = "#2f6db5") +
  geom_point(size = 2.6, colour = "#13325b") +
  facet_wrap(~vague, ncol = 1, scales = "free_y") +
  labs(x = "Différence d'AUC avec le seuil sur I1 (bootstrap par année)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(strip.text = element_text(face = "bold", hjust = 0), panel.grid.minor = element_blank())
ggsave("figures/figA_gain_auc.png", g, width = 7, height = 4.4, dpi = 300)

b <- tribble(~type, ~modele, ~v,
 "Pertes en année sèche\n(100 cas)", "Seuil sur I1", 87,
 "Pertes en année sèche\n(100 cas)", "Elastic net", 77,
 "Pertes en année normale\n(283 cas)", "Seuil sur I1", 22.6,
 "Pertes en année normale\n(283 cas)", "Elastic net", 38.5,
 "Pertes sévères\n(70 cas)", "Seuil sur I1", 41.4,
 "Pertes sévères\n(70 cas)", "Elastic net", 58.6) |>
 mutate(type = factor(type, unique(type)), modele = factor(modele, c("Seuil sur I1", "Elastic net")))
g2 <- ggplot(b, aes(type, v, fill = modele)) +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_text(aes(label = paste0(format(v, decimal.mark = ","), " %")), position = position_dodge(0.75), vjust = -0.4, size = 3.4) +
  scale_fill_manual(values = c("Seuil sur I1" = "grey65", "Elastic net" = "#2f6db5"), name = NULL) +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  labs(x = NULL, y = "Part des pertes détectées (%)") +
  theme_minimal(base_size = 11) + theme(legend.position = "top", panel.grid.major.x = element_blank())
ggsave("figures/figB_detection_type_annee.png", g2, width = 7, height = 4, dpi = 300)
