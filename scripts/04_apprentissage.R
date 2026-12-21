# =============================================================================
# 04_apprentissage.R  —  Semaine 4 du plan : apprentissage automatique
#
# Question : prédire si une année est une année de perte (1) ou non (0)
# à partir de I1, I2 et I3.
#
# Validation : on retire UNE ANNÉE ENTIÈRE à la fois. Toutes les cellules de
# cette année vont dans le test, le modèle apprend sur les 34 autres années.
# (Les cellules d'une même année partagent la même météo : les mélanger entre
# apprentissage et test rendrait les scores trop optimistes.)
#
# 3 modèles :
#   A. seuil sur le meilleur indice (I1) : plus I1 est bas, plus le risque est haut
#   B. régression logistique  perte ~ I1 + I2 + I3
#   C. gradient boosting (xgboost, réglages par défaut, 100 arbres)
#
# Seuil d'alerte (pour le rappel) : chaque modèle déclenche l'alerte dans la
# même proportion de cas que la fréquence des pertes observée sur les années
# d'apprentissage. Les trois modèles sont ainsi comparés à nombre d'alertes égal.
#
# Entrée  : data/processed/panel.csv
# Sorties : data/processed/tableau_modeles.csv, figures/roc_modeles.png
# =============================================================================

library(dplyr)
library(readr)
library(ggplot2)
library(pROC)
library(xgboost)

panel <- read_csv("data/processed/panel.csv", show_col_types = FALSE)
variables <- c("I1", "I2", "I3")
annees    <- sort(unique(panel$year))

# Seuil = quantile des scores d'apprentissage qui laisse passer une part
# d'alertes égale à la fréquence des pertes en apprentissage.
seuil_alerte <- function(score_appr, perte_appr) {
  quantile(score_appr, 1 - mean(perte_appr))
}

set.seed(2026)
resultats <- vector("list", length(annees))

for (k in seq_along(annees)) {
  a     <- annees[k]
  appr  <- filter(panel, year != a)
  test  <- filter(panel, year == a)

  # A. Seuil sur I1 (score = -I1 : grand score = peu de pluie = risque)
  score_A_appr <- -appr$I1
  score_A      <- -test$I1

  # B. Régression logistique
  logit        <- glm(perte ~ I1 + I2 + I3, family = binomial, data = appr)
  score_B_appr <- predict(logit, type = "response")
  score_B      <- predict(logit, newdata = test, type = "response")

  # C. Gradient boosting
  d_appr <- xgb.DMatrix(as.matrix(appr[, variables]), label = appr$perte)
  d_test <- xgb.DMatrix(as.matrix(test[, variables]))
  gb     <- xgb.train(params  = list(objective = "binary:logistic"),
                      data    = d_appr, nrounds = 100, verbose = 0)
  score_C_appr <- predict(gb, d_appr)
  score_C      <- predict(gb, d_test)

  resultats[[k]] <- tibble(
    year    = a,
    cell_id = test$cell_id,
    perte   = test$perte,
    score_A = score_A, alerte_A = score_A >= seuil_alerte(score_A_appr, appr$perte),
    score_B = score_B, alerte_B = score_B >= seuil_alerte(score_B_appr, appr$perte),
    score_C = score_C, alerte_C = score_C >= seuil_alerte(score_C_appr, appr$perte))
}
resultats <- bind_rows(resultats)

# --- AUC et rappel -----------------------------------------------------------
noms <- c(A = "Seuil sur le meilleur indice (I1)",
          B = "Régression logistique",
          C = "Gradient boosting")

rocs <- lapply(c(A = "score_A", B = "score_B", C = "score_C"), function(s)
  roc(resultats$perte, resultats[[s]], levels = c(0, 1),
      direction = "<", quiet = TRUE))

rappel <- function(alerte) mean(alerte[resultats$perte == 1])

tableau <- tibble(
  modele    = noms,
  AUC       = round(sapply(rocs, function(r) as.numeric(auc(r))), 3),
  IC95_AUC  = sapply(rocs, function(r) {
                ic <- ci.auc(r); sprintf("[%.3f ; %.3f]", ic[1], ic[3]) }),
  rappel_pc = round(100 * c(rappel(resultats$alerte_A),
                            rappel(resultats$alerte_B),
                            rappel(resultats$alerte_C)), 1),
  faux_neg  = c(sum(!resultats$alerte_A & resultats$perte == 1),
                sum(!resultats$alerte_B & resultats$perte == 1),
                sum(!resultats$alerte_C & resultats$perte == 1)))

cat("Validation : une année retirée à la fois (", length(annees), "plis )\n")
cat("Années de perte dans le test :", sum(resultats$perte), "sur",
    nrow(resultats), "\n\n")
print(as.data.frame(tableau), row.names = FALSE)
write_csv(tableau, "data/processed/tableau_modeles.csv")

# Les AUC sont-elles différentes ? Test de DeLong (courbes appariées)
cat("\nTest de DeLong (H0 : même AUC) :\n")
cat("  logistique vs seuil I1 : p =",
    signif(roc.test(rocs$B, rocs$A)$p.value, 3), "\n")
cat("  boosting   vs seuil I1 : p =",
    signif(roc.test(rocs$C, rocs$A)$p.value, 3), "\n")
cat("  boosting   vs logistique : p =",
    signif(roc.test(rocs$C, rocs$B)$p.value, 3), "\n")

# --- Courbes ROC sur une même figure -----------------------------------------
names(rocs) <- sprintf("%s (AUC = %.2f)", noms, tableau$AUC)
fig <- ggroc(rocs, legacy.axes = TRUE, linewidth = 0.8) +
  geom_abline(linetype = "dashed", colour = "grey60") +
  labs(x = "1 - spécificité (fausses alertes)",
       y = "Sensibilité (pertes détectées)", colour = NULL) +
  coord_equal() +
  theme_minimal() +
  theme(legend.position = "bottom", legend.direction = "vertical")

dir.create("figures", showWarnings = FALSE)
ggsave("figures/roc_modeles.png", fig, width = 6, height = 6.5, dpi = 200)
cat("\nFigure enregistrée : figures/roc_modeles.png\n")
