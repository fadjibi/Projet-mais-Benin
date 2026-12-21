# =============================================================================
# 08_extremes_incertitude.R  —  Les modèles tiennent-ils dans les années
# extrêmes, et quelle confiance accorder à leurs probabilités ?
#
# Entrée  : data/processed/predictions_loyo.csv (créé par 07, prédictions
#           faites sans jamais voir l'année testée)
# Sorties : data/processed/extremes.csv, data/processed/incertitude.csv
#           figures/fiabilite.png, figures/bootstrap_auc.png
#
# Partie 1 — Extrêmes
#   a. pertes sévères (r < -25 %) : part détectée par chaque modèle ;
#   b. années sèches (anomalie de I1 < -1 écart-type) contre années normales ;
#   c. dépendance de queue empirique : si r est dans ses q % les plus bas,
#      quelle chance que le score du modèle soit dans ses q % les plus hauts ?
#      (même idée que le lambda de la copule de Clayton, mais pour chaque modèle)
# Partie 2 — Incertitude
#   a. score de Brier et courbe de fiabilité (calibration des probabilités) ;
#   b. intervalles de confiance par bootstrap PAR ANNÉE (on tire des années
#      entières, car les cellules d'une même année ne sont pas indépendantes).
# =============================================================================

library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)

res  <- read_csv("data/processed/predictions_loyo.csv", show_col_types = FALSE)
noms <- c(A = "Seuil sur I1", B = "Logistique I1-I3", C = "Elastic net",
          D = "Forêt aléatoire", E = "xgboost réglé")
modeles <- names(noms)

# AUC rapide (statistique de Mann-Whitney)
auc_rapide <- function(y, s) {
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
# Risque de base : % de pertes non détectées à taux de fausses alertes fixé
risque_base <- function(y, s, fa = 0.20) {
  seuil <- quantile(s[y == 0], 1 - fa)
  100 * mean(s[y == 1] <= seuil)
}

# =============================================================================
# Partie 1 — Extrêmes
# =============================================================================
severe <- res$r < -0.25
sec    <- res$z_I1 < -1

extremes <- tibble(
  modele = noms,
  # a. pertes sévères détectées (mêmes alertes que dans 07)
  detect_severes_pc = sapply(modeles, function(m)
    round(100 * mean(res[[paste0("alerte_", m)]][severe]), 1)),
  # AUC « perte sévère contre année sans perte » (pertes modérées exclues)
  AUC_severe = sapply(modeles, function(m) {
    garder <- severe | res$perte == 0
    round(auc_rapide(as.integer(severe[garder]), res[[m]][garder]), 3) }),
  # b. rappel en année sèche / normale
  rappel_sec_pc    = sapply(modeles, function(m)
    round(100 * mean(res[[paste0("alerte_", m)]][res$perte == 1 & sec]), 1)),
  rappel_normal_pc = sapply(modeles, function(m)
    round(100 * mean(res[[paste0("alerte_", m)]][res$perte == 1 & !sec]), 1)),
  # c. dépendance de queue empirique à 10 % et 5 %
  queue_10pc = sapply(modeles, function(m)
    round(mean(res[[m]][res$r <= quantile(res$r, 0.10)] >=
               quantile(res[[m]], 0.90)), 3)),
  queue_5pc  = sapply(modeles, function(m)
    round(mean(res[[m]][res$r <= quantile(res$r, 0.05)] >=
               quantile(res[[m]], 0.95)), 3)))

cat("Pertes sévères (r < -25 %) :", sum(severe), "| pertes en année sèche :",
    sum(res$perte == 1 & sec), "| en année normale :", sum(res$perte == 1 & !sec), "\n")
cat("(queue_q : P(score dans ses q % les plus hauts | r dans ses q % les plus bas) ;",
    "sans lien, elle vaudrait q)\n\n")
print(as.data.frame(extremes), row.names = FALSE)
write_csv(extremes, "data/processed/extremes.csv")

# =============================================================================
# Partie 2a — Calibration des probabilités (modèles B à E ; le seuil A ne
# donne pas de probabilité)
# =============================================================================
proba <- c("B", "C", "D", "E")
p_clim <- mean(res$perte)          # prévision naïve : toujours la fréquence moyenne
brier_clim <- mean((res$perte - p_clim)^2)

brier <- tibble(
  modele = noms[proba],
  brier  = sapply(proba, function(m) round(mean((res[[m]] - res$perte)^2), 4)),
  skill  = sapply(proba, function(m)
    round(1 - mean((res[[m]] - res$perte)^2) / brier_clim, 3)))
cat("\n=== Score de Brier (plus bas = mieux) ; skill > 0 = mieux que la fréquence moyenne ===\n")
cat("Brier de la fréquence moyenne :", round(brier_clim, 4), "\n")
print(as.data.frame(brier), row.names = FALSE)

fiab <- res |>
  select(perte, all_of(proba)) |>
  pivot_longer(all_of(proba), names_to = "m", values_to = "p") |>
  group_by(m) |>
  mutate(classe = ntile(p, 10)) |>
  group_by(m, classe) |>
  summarise(p_moy = mean(p), freq = mean(perte), n = n(), .groups = "drop") |>
  mutate(modele = noms[m])

fig_fiab <- ggplot(fiab, aes(p_moy, freq, colour = modele)) +
  geom_abline(linetype = "dashed", colour = "grey60") +
  geom_line() + geom_point(aes(size = n), show.legend = FALSE) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Probabilité de perte prédite (moyenne par décile)",
       y = "Fréquence de perte observée", colour = NULL) +
  theme_minimal() + theme(legend.position = "bottom", legend.direction = "vertical")
ggsave("figures/fiabilite.png", fig_fiab, width = 6, height = 7, dpi = 200)

# =============================================================================
# Partie 2b — Bootstrap par année
# =============================================================================
set.seed(2026)
B <- 1000
annees <- unique(res$year)
par_annee <- split(seq_len(nrow(res)), res$year)

boot <- replicate(B, {
  tirage <- unlist(par_annee[as.character(sample(annees, replace = TRUE))])
  d <- res[tirage, ]
  c(sapply(modeles, function(m) auc_rapide(d$perte, d[[m]])),
    sapply(modeles, function(m) risque_base(d$perte, d[[m]])))
})
boot <- t(boot)
colnames(boot) <- c(paste0("AUC_", modeles), paste0("RB_", modeles))

ic <- function(x) sprintf("[%.3f ; %.3f]", quantile(x, 0.025, na.rm = TRUE),
                          quantile(x, 0.975, na.rm = TRUE))
incert <- tibble(
  modele        = noms,
  AUC           = sapply(modeles, function(m) round(auc_rapide(res$perte, res[[m]]), 3)),
  IC95_AUC      = sapply(modeles, function(m) ic(boot[, paste0("AUC_", m)])),
  diff_vs_seuil = sapply(modeles, function(m)
    ic(boot[, paste0("AUC_", m)] - boot[, "AUC_A"])),
  P_mieux_seuil = sapply(modeles, function(m)
    round(mean(boot[, paste0("AUC_", m)] > boot[, "AUC_A"], na.rm = TRUE), 3)),
  RB_FA20_pc    = sapply(modeles, function(m) round(risque_base(res$perte, res[[m]]), 1)),
  IC95_RB       = sapply(modeles, function(m) {
    x <- boot[, paste0("RB_", m)]
    sprintf("[%.1f ; %.1f]", quantile(x, 0.025), quantile(x, 0.975)) }))

cat("\n=== Bootstrap par année (", B, "tirages ) ===\n")
cat("diff_vs_seuil : IC de AUC(modèle) - AUC(seuil I1) ; s'il ne contient pas 0,",
    "la différence est solide\n")
cat("RB_FA20 : % de pertes non indemnisées à 20 % de fausses alertes\n\n")
print(as.data.frame(incert), row.names = FALSE)
write_csv(left_join(incert, brier, by = "modele"), "data/processed/incertitude.csv")

fig_boot <- as_tibble(boot[, paste0("AUC_", modeles)]) |>
  pivot_longer(everything(), names_to = "m", values_to = "AUC") |>
  mutate(modele = factor(noms[sub("AUC_", "", m)], rev(noms))) |>
  ggplot(aes(AUC, modele)) +
  geom_violin(fill = "steelblue", alpha = 0.4) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey60") +
  labs(x = "AUC (bootstrap par année)", y = NULL) +
  theme_minimal()
ggsave("figures/bootstrap_auc.png", fig_boot, width = 7, height = 4, dpi = 200)

cat("\nFigures : figures/fiabilite.png, figures/bootstrap_auc.png\n")
