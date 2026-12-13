# =============================================================================
# 07_apprentissage_avance.R  —  Apprentissage automatique avec variables enrichies
#
# Entrée  : data/processed/features.csv (créé par 06_variables.R)
# Sorties : data/processed/tableau_modeles_avance.csv
#           data/processed/predictions_loyo.csv
#           data/processed/risque_base.csv
#           figures/roc_modeles_avance.png
#           figures/importance_variables.png
#
# Validation honnête : on retire une année entière (a) à la fois, et TOUT ce
# qui dépend des données est recalculé sans l'année a :
#   - la tendance des rendements de chaque cellule (donc r et la perte) ;
#   - les anomalies (moyenne et écart-type de chaque cellule) ;
#   - le réglage des modèles (lambda de l'elastic net, nombre d'arbres xgboost),
#     choisi par une validation interne sur les années d'apprentissage.
# L'année a+1 est aussi retirée de l'apprentissage : sa variable « perte de
# l'année précédente » contient la réponse de l'année a.
# Les réglages (profondeur, taux d'apprentissage...) sont fixés à l'avance,
# pas choisis en regardant les résultats du test.
#
# Modèles comparés :
#   A. seuil sur I1                       (référence du plan)
#   B. régression logistique I1 + I2 + I3 (référence du plan)
#   C. elastic net (logistique pénalisée, toutes les variables)
#   D. forêt aléatoire (ranger)
#   E. xgboost réglé (arbres peu profonds, régularisation, arrêt précoce)
# =============================================================================

library(dplyr)
library(readr)
library(ggplot2)
library(pROC)
library(glmnet)
library(ranger)
library(xgboost)

set.seed(2026)
f <- read_csv("data/processed/features.csv", show_col_types = FALSE) |>
  arrange(cell_id, year)

identifiants <- c("cell_id", "lon", "lat", "year", "yield")
meteo  <- setdiff(names(f), identifiants)          # variables météo brutes
annees <- sort(unique(f$year))

# -----------------------------------------------------------------------------
# Préparation d'un pli : tout est calculé SANS l'année a
# (a = NA : on utilise toutes les années, seulement pour l'importance finale)
# -----------------------------------------------------------------------------
preparer_pli <- function(f, a) {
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

# xgboost : réglages fixés à l'avance, nombre d'arbres choisi en interne
params_xgb <- list(objective = "binary:logistic", eta = 0.05, max_depth = 2,
                   min_child_weight = 5, subsample = 0.8, colsample_bytree = 0.8,
                   lambda = 5)
grille_arbres <- c(50, 100, 200, 400)

logloss <- function(y, p) { p <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  -mean(y * log(p) + (1 - y) * log(1 - p)) }

# -----------------------------------------------------------------------------
# Validation : une année retirée à la fois
# -----------------------------------------------------------------------------
resultats <- vector("list", length(annees))
for (k in seq_along(annees)) {
  a <- annees[k]
  cat(sprintf("Pli %2d / %d (test = %d)\n", k, length(annees), a))

  d     <- preparer_pli(f, a)
  vars  <- variables_ml(d)
  appr  <- filter(d, year != a, year != a + 1)
  test  <- filter(d, year == a)
  X_appr <- as.matrix(appr[, vars]); X_test <- as.matrix(test[, vars])

  # Validation interne : années d'apprentissage réparties en 5 groupes
  ann_appr <- unique(appr$year)
  groupe   <- setNames(sample(rep(1:5, length.out = length(ann_appr))), ann_appr)
  foldid   <- groupe[as.character(appr$year)]

  # A. Seuil sur I1
  sA_appr <- -appr$I1; sA <- -test$I1

  # B. Logistique sur I1, I2, I3
  mB <- glm(perte ~ I1 + I2 + I3, family = binomial, data = appr)
  sB_appr <- predict(mB, type = "response")
  sB      <- predict(mB, newdata = test, type = "response")

  # C. Elastic net (alpha = 0,5), lambda choisi par validation interne par année
  mC <- cv.glmnet(X_appr, appr$perte, family = "binomial", alpha = 0.5,
                  foldid = foldid)
  sC_appr <- as.numeric(predict(mC, X_appr, s = "lambda.1se", type = "response"))
  sC      <- as.numeric(predict(mC, X_test, s = "lambda.1se", type = "response"))

  # D. Forêt aléatoire (seuil calé sur les prédictions hors sac, non biaisées)
  mD <- ranger(x = as.data.frame(X_appr), y = factor(appr$perte),
               probability = TRUE, num.trees = 500, min.node.size = 20)
  sD_appr <- mD$predictions[, "1"]
  sD      <- predict(mD, as.data.frame(X_test))$predictions[, "1"]

  # E. xgboost : nombre d'arbres choisi sur un groupe d'années mis de côté
  val     <- foldid == 1
  d_fit   <- xgb.DMatrix(X_appr[!val, ], label = appr$perte[!val])
  perf    <- sapply(grille_arbres, function(n) {
    m <- xgb.train(params = params_xgb, data = d_fit, nrounds = n, verbose = 0)
    logloss(appr$perte[val], predict(m, xgb.DMatrix(X_appr[val, ])))
  })
  n_opt   <- grille_arbres[which.min(perf)]
  mE      <- xgb.train(params = params_xgb, nrounds = n_opt, verbose = 0,
                       data = xgb.DMatrix(X_appr, label = appr$perte))
  sE_appr <- predict(mE, xgb.DMatrix(X_appr))
  sE      <- predict(mE, xgb.DMatrix(X_test))

  alerte <- function(s, s_appr) s >= seuil_alerte(s_appr, appr$perte)
  resultats[[k]] <- tibble(
    year = a, cell_id = test$cell_id, perte = test$perte,
    r = test$r, z_I1 = test$z_I1,
    A = sA, B = sB, C = sC, D = sD, E = sE,
    alerte_A = alerte(sA, sA_appr), alerte_B = alerte(sB, sB_appr),
    alerte_C = alerte(sC, sC_appr), alerte_D = alerte(sD, sD_appr),
    alerte_E = alerte(sE, sE_appr), arbres_xgb = n_opt)
}
resultats <- bind_rows(resultats)
write_csv(resultats, "data/processed/predictions_loyo.csv")

# -----------------------------------------------------------------------------
# Résultats
# -----------------------------------------------------------------------------
noms <- c(A = "Seuil sur I1", B = "Logistique I1-I3", C = "Elastic net",
          D = "Forêt aléatoire", E = "xgboost réglé")
rocs <- lapply(setNames(names(noms), names(noms)), function(m)
  roc(resultats$perte, resultats[[m]], levels = c(0, 1), direction = "<", quiet = TRUE))

pertes <- resultats$perte == 1
tableau <- tibble(
  modele       = noms,
  AUC          = round(sapply(rocs, function(r) as.numeric(auc(r))), 3),
  IC95_AUC     = sapply(rocs, function(r) {
                   ic <- ci.auc(r); sprintf("[%.3f ; %.3f]", ic[1], ic[3]) }),
  rappel_pc    = round(100 * sapply(names(noms), function(m)
                   mean(resultats[[paste0("alerte_", m)]][pertes])), 1),
  alertes_pc   = round(100 * sapply(names(noms), function(m)
                   mean(resultats[[paste0("alerte_", m)]])), 1),
  faux_neg     = sapply(names(noms), function(m)
                   sum(!resultats[[paste0("alerte_", m)]][pertes])),
  p_vs_seuil   = c(NA, sapply(c("B", "C", "D", "E"), function(m)
                   signif(roc.test(rocs[[m]], rocs$A)$p.value, 3))))

cat("\nValidation : une année retirée à la fois (", length(annees), "plis )\n")
cat("Années de perte :", sum(pertes), "sur", nrow(resultats), "\n")
cat("(p_vs_seuil : test de DeLong, H0 = même AUC que le seuil sur I1)\n\n")
print(as.data.frame(tableau), row.names = FALSE)
cat("\nNombre d'arbres xgboost choisi par pli :\n")
print(table(resultats |> distinct(year, arbres_xgb) |> pull(arbres_xgb)))
write_csv(tableau, "data/processed/tableau_modeles_avance.csv")

# -----------------------------------------------------------------------------
# Risque de base d'une assurance indicielle
# À taux de fausses alertes FIXÉ (années normales où l'assurance paierait
# quand même), quelle part des vraies pertes reste NON indemnisée ?
# C'est le risque de base : l'agriculteur perd sa récolte et n'est pas payé.
# -----------------------------------------------------------------------------
risque_base <- function(fa) {
  sapply(rocs, function(r) {
    sens <- coords(r, x = 1 - fa, input = "specificity", ret = "sensitivity",
                   transpose = TRUE)
    round(100 * (1 - max(sens)), 1)
  })
}
tableau_rb <- tibble(modele = noms,
                     `FA 10 %` = risque_base(0.10),
                     `FA 20 %` = risque_base(0.20),
                     `FA 30 %` = risque_base(0.30))
cat("\n=== Risque de base : % des pertes NON détectées, à taux de fausses alertes (FA) fixé ===\n")
print(as.data.frame(tableau_rb), row.names = FALSE)
write_csv(tableau_rb, "data/processed/risque_base.csv")

# Courbes ROC
names(rocs) <- sprintf("%s (AUC = %.2f)", noms, tableau$AUC)
fig_roc <- ggroc(rocs, legacy.axes = TRUE, linewidth = 0.8) +
  geom_abline(linetype = "dashed", colour = "grey60") +
  labs(x = "1 - spécificité (fausses alertes)",
       y = "Sensibilité (pertes détectées)", colour = NULL) +
  coord_equal() + theme_minimal() +
  theme(legend.position = "bottom", legend.direction = "vertical")
ggsave("figures/roc_modeles_avance.png", fig_roc, width = 6, height = 7, dpi = 200)

# Importance des variables : forêt ajustée sur toutes les années.
# Sert seulement à interpréter, pas à évaluer.
d_tout <- preparer_pli(f, NA)
v_tout <- variables_ml(d_tout)
rf_tout <- ranger(x = as.data.frame(d_tout[, v_tout]), y = factor(d_tout$perte),
                  probability = TRUE, num.trees = 500, min.node.size = 20,
                  importance = "permutation")
imp <- sort(rf_tout$variable.importance, decreasing = TRUE)[1:15]
fig_imp <- tibble(variable = factor(names(imp), rev(names(imp))), importance = imp) |>
  ggplot(aes(importance, variable)) + geom_col(fill = "steelblue") +
  labs(x = "Importance par permutation (forêt aléatoire)", y = NULL) +
  theme_minimal()
ggsave("figures/importance_variables.png", fig_imp, width = 6, height = 5, dpi = 200)

cat("\nFigures : figures/roc_modeles_avance.png, figures/importance_variables.png\n")
cat("\n15 variables les plus importantes :\n"); print(round(imp, 4))
