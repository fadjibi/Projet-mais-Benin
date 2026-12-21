# =============================================================================
# 09_conforme_desequilibre.R  —  Garanties et événements rares
#
# Entrée  : data/processed/features.csv (créé par 06) + scripts/outils_ml.R
# Sorties : data/processed/conforme_par_annee.csv, data/processed/severes_ponderation.csv
#           figures/couverture_par_annee.png
#
# Partie 1 — Prédiction conforme (classification perte / normale)
#   Au lieu d'une seule réponse, le modèle rend un ENSEMBLE :
#     {perte}, {normale}, {perte, normale} (= « je ne sais pas »), ou {}.
#   Version « par classe » (Mondrian) : pour chaque classe k,
#     P(la vraie classe est dans l'ensemble | classe = k) >= 1 - alpha,
#   donc au plus alpha = 10 % des vraies pertes sont manquées.
#   La garantie est exacte si les années sont échangeables (pas de changement
#   de climat entre calibration et test). On la VÉRIFIE donc année par année,
#   puis sur les pertes sévères et les années sèches.
#   Dans chaque pli (une année a retirée) : modèle (forêt aléatoire) appris sur
#   ~70 % des autres années, calibration sur les ~30 % restantes, test sur a.
#   L'année a+1 est retirée (variable « année précédente »).
#
# Partie 2 — Pertes sévères (r < -25 %) et déséquilibre des classes
#   Forêt aléatoire et elastic net, sans puis avec pondération
#   (poids des pertes sévères = nombre de non-sévères / nombre de sévères).
# =============================================================================

library(dplyr)
library(readr)
library(ggplot2)
library(pROC)
library(glmnet)
library(ranger)

source("scripts/outils_ml.R")

alpha <- 0.10
set.seed(2026)
f <- read_csv("data/processed/features.csv", show_col_types = FALSE) |>
  arrange(cell_id, year)
annees <- sort(unique(f$year))

# Quantile conforme d'une classe : (ceiling((n+1)(1-alpha)))-ième plus petit score
quantile_conforme <- function(s, alpha) {
  n <- length(s); k <- ceiling((n + 1) * (1 - alpha))
  if (k > n) Inf else sort(s)[k]
}

foret <- function(X, y, poids = NULL)
  ranger(x = as.data.frame(X), y = factor(y, levels = 0:1), probability = TRUE,
         num.trees = 500, min.node.size = 20, case.weights = poids)
proba_foret <- function(m, X) predict(m, as.data.frame(X))$predictions[, "1"]

sorties <- vector("list", length(annees))
for (k in seq_along(annees)) {
  a <- annees[k]
  cat(sprintf("Pli %2d / %d (test = %d)\n", k, length(annees), a))

  d    <- preparer_pli(f, a) |> mutate(severe = as.integer(r < -0.25))
  vars <- variables_ml(d)
  appr <- filter(d, year != a, year != a + 1)
  test <- filter(d, year == a)
  X_test <- as.matrix(test[, vars])

  # ---------------- Partie 1 : prédiction conforme -------------------------
  ann_appr <- unique(appr$year)
  ann_cal  <- sample(ann_appr, round(0.3 * length(ann_appr)))
  propre   <- filter(appr, !year %in% ann_cal)
  cal      <- filter(appr,  year %in% ann_cal)

  m_conf <- foret(as.matrix(propre[, vars]), propre$perte)
  p_cal  <- proba_foret(m_conf, as.matrix(cal[, vars]))
  p_test <- proba_foret(m_conf, X_test)

  # Score de non-conformité : 1 - probabilité donnée à la vraie classe
  q1 <- quantile_conforme(1 - p_cal[cal$perte == 1], alpha)   # classe perte
  q0 <- quantile_conforme(p_cal[cal$perte == 0],     alpha)   # classe normale

  # ---------------- Partie 2 : pertes sévères, avec / sans poids -----------
  X_appr <- as.matrix(appr[, vars]); y_sev <- appr$severe
  w      <- ifelse(y_sev == 1, sum(y_sev == 0) / max(1, sum(y_sev == 1)), 1)
  groupe <- setNames(sample(rep(1:5, length.out = length(ann_appr))), ann_appr)
  foldid <- groupe[as.character(appr$year)]

  rf0 <- foret(X_appr, y_sev)
  rf1 <- foret(X_appr, y_sev, poids = w)
  en0 <- cv.glmnet(X_appr, y_sev, family = "binomial", alpha = 0.5, foldid = foldid)
  en1 <- cv.glmnet(X_appr, y_sev, family = "binomial", alpha = 0.5, foldid = foldid,
                   weights = w)
  pr_en <- function(m) as.numeric(predict(m, X_test, s = "lambda.min", type = "response"))

  sorties[[k]] <- tibble(
    year = a, cell_id = test$cell_id, perte = test$perte, severe = test$severe,
    r = test$r, z_I1 = test$z_I1,
    p_conf = p_test,
    dans_perte   = (1 - p_test) <= q1,
    dans_normale = p_test <= q0,
    rf_sans = proba_foret(rf0, X_test), rf_poids = proba_foret(rf1, X_test),
    en_sans = pr_en(en0),               en_poids = pr_en(en1))
}
res <- bind_rows(sorties) |>
  mutate(couvert = ifelse(perte == 1, dans_perte, dans_normale),
         ensemble = case_when(dans_perte & dans_normale ~ "{perte, normale}",
                              dans_perte                ~ "{perte}",
                              dans_normale              ~ "{normale}",
                              TRUE                      ~ "{}"))

# =============================================================================
# Partie 1 — Vérification de la garantie
# =============================================================================
cat("\n=== Prédiction conforme par classe, alpha =", alpha,
    "(couverture visée >= ", 100 * (1 - alpha), "%) ===\n")
couv <- function(x) round(100 * mean(x), 1)
cat("Couverture des vraies pertes          :", couv(res$couvert[res$perte == 1]), "%\n")
cat("Couverture des années normales        :", couv(res$couvert[res$perte == 0]), "%\n")
cat("Couverture des pertes SÉVÈRES         :", couv(res$couvert[res$severe == 1]), "%\n")
cat("Couverture des pertes en année SÈCHE  :",
    couv(res$couvert[res$perte == 1 & res$z_I1 < -1]), "%\n")

par_annee <- res |>
  group_by(year) |>
  summarise(n_pertes = sum(perte),
            couv_pertes = ifelse(n_pertes > 0, mean(couvert[perte == 1]), NA),
            couv_tout   = mean(couvert), .groups = "drop")
write_csv(par_annee, "data/processed/conforme_par_annee.csv")
ok <- par_annee$couv_pertes[!is.na(par_annee$couv_pertes)]
cat("\nPar année (années avec au moins une perte :", length(ok), ")\n")
cat("  couverture des pertes : min", couv(min(ok)), "% | médiane", couv(median(ok)),
    "% | années sous 90 % :", sum(ok < 0.9), "\n")

cat("\nComposition des ensembles (en % des cas) :\n")
print(round(100 * prop.table(table(Classe = ifelse(res$perte == 1, "perte", "normale"),
                                   Ensemble = res$ensemble), 1), 1))
cat("Lecture assurance : {perte} = indemniser ; {perte, normale} = vérifier sur le",
    "terrain ; {normale} = ne pas indemniser.\n")

fig <- ggplot(par_annee, aes(year, couv_pertes)) +
  geom_hline(yintercept = 1 - alpha, linetype = "dashed", colour = "firebrick") +
  geom_col(aes(alpha = n_pertes), fill = "steelblue") +
  scale_alpha_continuous(range = c(0.3, 1), name = "Nombre de pertes") +
  labs(x = NULL, y = "Part des vraies pertes couvertes") +
  theme_minimal()
ggsave("figures/couverture_par_annee.png", fig, width = 8, height = 4, dpi = 200)

# =============================================================================
# Partie 2 — Pertes sévères : effet de la pondération
# =============================================================================
modeles <- c(rf_sans = "Forêt, sans poids", rf_poids = "Forêt, pondérée",
             en_sans = "Elastic net, sans poids", en_poids = "Elastic net, pondéré")
y <- res$severe
sev <- tibble(
  modele        = modeles,
  AUC           = sapply(names(modeles), function(m)
                    round(as.numeric(auc(roc(y, res[[m]], levels = c(0, 1),
                                             direction = "<", quiet = TRUE))), 3)),
  RB_FA20_pc    = sapply(names(modeles), function(m) round(risque_base(y, res[[m]]), 1)),
  rappel_0.5_pc = sapply(names(modeles), function(m) round(100 * mean(res[[m]][y == 1] > 0.5), 1)),
  FA_0.5_pc     = sapply(names(modeles), function(m) round(100 * mean(res[[m]][y == 0] > 0.5), 1)),
  brier         = sapply(names(modeles), function(m) round(mean((res[[m]] - y)^2), 4)),
  proba_moy_pc  = sapply(names(modeles), function(m) round(100 * mean(res[[m]]), 1)))

cat("\n=== Pertes sévères (r < -25 %) :", sum(y), "sur", length(y),
    "soit", round(100 * mean(y), 1), "% ===\n")
cat("RB_FA20 : % de pertes sévères manquées à 20 % de fausses alertes ;",
    "rappel/FA_0.5 : avec le seuil par défaut 0,5\n\n")
print(as.data.frame(sev), row.names = FALSE)
write_csv(sev, "data/processed/severes_ponderation.csv")
cat("\nFigure : figures/couverture_par_annee.png\n")
