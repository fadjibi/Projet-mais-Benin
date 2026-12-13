# =============================================================================
# 10_tentative_finale.R  —  Dernière tentative d'apprentissage, DÉFINIE À L'AVANCE
#
# Protocole fixé le 13 décembre 2026, AVANT tout lancement sur les vraies
# données. Rien ci-dessous ne doit être modifié après avoir vu les résultats.
# Le script est lancé une seule fois et son résultat est rapporté tel quel.
#
# Constat qui motive les choix (script 07) : les pertes se jouent surtout année
# par année, on n'a que 35 années indépendantes, et 30 variables + des modèles
# flexibles apprennent par cœur.
#
# CHOIX 1 — Cible continue : on prédit r (écart relatif au rendement de
#   tendance) au lieu de perte oui/non. Une année de perte = r prédit bas.
#   Score d'alerte = -r prédit.
# CHOIX 2 — Dix variables choisies pour des raisons agronomiques, en anomalie
#   par rapport au climat de chaque cellule :
#   I1, I2, I3, début de saison, durée de saison, plus longue séquence sèche
#   pendant la floraison, jours de pluie, Tmax pendant la floraison, jours
#   au-dessus de 35 °C, + r de l'année précédente.
#   (Si les températures manquent, les deux variables de température sont omises.)
# CHOIX 3 — Trois modèles seulement (pour limiter les comparaisons multiples) :
#   M1. régression ridge (glmnet, alpha = 0, lambda.min par validation interne
#       sur les années d'apprentissage) ;
#   M2. modèle mixte r ~ variables + (1 + I1 | cellule) : chaque cellule a sa
#       propre sensibilité à la pluie de la saison (« effet cellule ») ;
#       si lmer ne converge pas ou donne un ajustement singulier (variance
#       de pente estimée à 0) dans un pli : (1 | cellule) ;
#   M3. xgboost MONOTONE : plus de pluie, une saison plus longue ou plus de
#       jours de pluie ne peuvent pas faire baisser r ; un début plus tardif,
#       une séquence sèche plus longue ou plus de chaleur ne peuvent pas le
#       faire monter. Profondeur 2, eta 0,05, min_child_weight 10,
#       subsample 0,8, lambda 5 ; nombre d'arbres (50/100/200/400) choisi sur
#       un groupe d'années d'apprentissage mis de côté.
#   Référence : seuil sur I1 (score = -I1), comme dans 04 et 07.
# Validation : une année retirée à la fois ; tendance, anomalies et réglages
#   recalculés sans elle ; année suivante retirée de l'apprentissage.
#
# CRITÈRES (fixés à l'avance)
#   Principal : AUC pour détecter les années de perte (r < -10 %).
#   Secondaire : risque de base à 20 % de fausses alertes ; RMSE de r.
#   Règle de décision : un modèle « bat » I1 seulement si l'intervalle de
#   confiance bootstrap par année de AUC(modèle) - AUC(I1), au niveau
#   1 - 0,05/3 (correction de Bonferroni pour 3 modèles), est entièrement
#   au-dessus de 0.
#
# Entrée  : data/processed/features.csv + scripts/outils_ml.R
# Sorties : data/processed/tentative_finale.csv, data/processed/predictions_finale.csv
#           figures/roc_tentative_finale.png
# =============================================================================

library(dplyr)
library(readr)
library(ggplot2)
library(pROC)
library(glmnet)
library(lme4)
library(xgboost)

source("scripts/outils_ml.R")   # preparer_pli(), risque_base()

set.seed(2026)
f <- read_csv("data/processed/features.csv", show_col_types = FALSE) |>
  arrange(cell_id, year)
annees <- sort(unique(f$year))

# --- Variables et contraintes de monotonie (sens de l'effet sur r) ----------
sens <- c(I1 = 1, I2 = 1, I3 = 1, debut = -1, duree = 1, sec_max_flo = -1,
          jours_pluie_js = 1, tmax_flo = -1, jours_35 = -1)
sens <- sens[names(sens) %in% names(f)]
vars <- c(paste0("z_", names(sens)), "r_prec")
monotone <- paste0("(", paste(c(sens, 0), collapse = ","), ")")   # r_prec : libre
cat("Variables :", paste(vars, collapse = ", "), "\n")
cat("Contraintes de monotonie :", monotone, "\n\n")

params_xgb <- list(objective = "reg:squarederror", eta = 0.05, max_depth = 2,
                   min_child_weight = 10, subsample = 0.8, colsample_bytree = 1,
                   lambda = 5, monotone_constraints = monotone)
grille_arbres <- c(50, 100, 200, 400)

formule_pente <- as.formula(paste("r ~", paste(vars, collapse = " + "),
                                  "+ (1 + z_I1 | cell_id)"))
formule_simple <- as.formula(paste("r ~", paste(vars, collapse = " + "),
                                   "+ (1 | cell_id)"))
ajuste_mixte <- function(donnees) {
  m <- tryCatch(suppressMessages(lmer(formule_pente, data = donnees)),
                warning = function(w) NULL, error = function(e) NULL)
  if (is.null(m) || isSingular(m)) m <- suppressMessages(lmer(formule_simple, data = donnees))
  m
}

# =============================================================================
# Validation : une année retirée à la fois
# =============================================================================
sorties <- vector("list", length(annees))
for (k in seq_along(annees)) {
  a <- annees[k]
  cat(sprintf("Pli %2d / %d (test = %d)\n", k, length(annees), a))

  d    <- preparer_pli(f, a)
  appr <- filter(d, year != a, year != a + 1)
  test <- filter(d, year == a)
  X_appr <- as.matrix(appr[, vars]); X_test <- as.matrix(test[, vars])

  ann_appr <- unique(appr$year)
  groupe   <- setNames(sample(rep(1:5, length.out = length(ann_appr))), ann_appr)
  foldid   <- groupe[as.character(appr$year)]

  # M1. Ridge
  m1 <- cv.glmnet(X_appr, appr$r, family = "gaussian", alpha = 0, foldid = foldid)
  r1 <- as.numeric(predict(m1, X_test, s = "lambda.min"))

  # M2. Modèle mixte avec effet cellule
  m2 <- ajuste_mixte(appr)
  r2 <- predict(m2, newdata = test, allow.new.levels = TRUE)
  pente <- length(lme4::VarCorr(m2)$cell_id) > 1

  # M3. xgboost monotone
  val   <- foldid == 1
  d_fit <- xgb.DMatrix(X_appr[!val, ], label = appr$r[!val])
  perf  <- sapply(grille_arbres, function(n) {
    m <- xgb.train(params = params_xgb, data = d_fit, nrounds = n, verbose = 0)
    sqrt(mean((appr$r[val] - predict(m, xgb.DMatrix(X_appr[val, ])))^2))
  })
  n_opt <- grille_arbres[which.min(perf)]
  m3 <- xgb.train(params = params_xgb, nrounds = n_opt, verbose = 0,
                  data = xgb.DMatrix(X_appr, label = appr$r))
  r3 <- predict(m3, xgb.DMatrix(X_test))

  sorties[[k]] <- tibble(year = a, cell_id = test$cell_id, r = test$r,
                         perte = test$perte, I1 = test$I1,
                         r_M1 = r1, r_M2 = r2, r_M3 = r3,
                         pente_cellule = pente, arbres = n_opt)
}
res <- bind_rows(sorties)
write_csv(res, "data/processed/predictions_finale.csv")

# =============================================================================
# Résultats
# =============================================================================
scores <- list(I1 = -res$I1, M1 = -res$r_M1, M2 = -res$r_M2, M3 = -res$r_M3)
noms   <- c(I1 = "Seuil sur I1", M1 = "Ridge", M2 = "Mixte (effet cellule)",
            M3 = "xgboost monotone")

auc_rapide <- function(y, s) {
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Bootstrap par année
B <- 2000
niveau <- 1 - 0.05 / 3
par_annee <- split(seq_len(nrow(res)), res$year)
boot <- t(replicate(B, {
  i <- unlist(par_annee[as.character(sample(annees, replace = TRUE))])
  sapply(scores, function(s) auc_rapide(res$perte[i], s[i]))
}))

bornes <- c((1 - niveau) / 2, 1 - (1 - niveau) / 2)
tableau <- tibble(
  modele      = noms,
  AUC         = round(sapply(scores, function(s) auc_rapide(res$perte, s)), 3),
  diff_vs_I1  = sapply(names(scores), function(m) {
                  q <- quantile(boot[, m] - boot[, "I1"], bornes)
                  sprintf("[%.3f ; %.3f]", q[1], q[2]) }),
  bat_I1      = sapply(names(scores), function(m)
                  m != "I1" && quantile(boot[, m] - boot[, "I1"], bornes[1]) > 0),
  RB_FA20_pc  = round(sapply(scores, function(s) risque_base(res$perte, s)), 1),
  RMSE_r      = c(NA, round(sqrt(sapply(c("r_M1", "r_M2", "r_M3"), function(v)
                  mean((res$r - res[[v]])^2))), 4)))

cat("\nValidation : une année retirée à la fois (", length(annees), "plis ) ;",
    sum(res$perte), "pertes sur", nrow(res), "\n")
cat("RMSE si l'on prédit toujours r = 0 (année normale) :",
    round(sqrt(mean(res$r^2)), 4), "\n")
cat("Intervalle de diff_vs_I1 au niveau", round(100 * niveau, 1),
    "% (Bonferroni, 3 modèles) ; bat_I1 = TRUE si entièrement au-dessus de 0\n\n")
print(as.data.frame(tableau), row.names = FALSE)
write_csv(tableau, "data/processed/tentative_finale.csv")

cat("\nPlis où le modèle mixte a gardé la pente par cellule :",
    sum(distinct(res, year, pente_cellule)$pente_cellule), "sur", length(annees), "\n")
cat("Nombre d'arbres xgboost choisi par pli :\n")
print(table(distinct(res, year, arbres)$arbres))

rocs <- lapply(scores, function(s)
  roc(res$perte, s, levels = c(0, 1), direction = "<", quiet = TRUE))
names(rocs) <- sprintf("%s (AUC = %.2f)", noms, tableau$AUC)
fig <- ggroc(rocs, legacy.axes = TRUE, linewidth = 0.8) +
  geom_abline(linetype = "dashed", colour = "grey60") +
  labs(x = "1 - spécificité (fausses alertes)",
       y = "Sensibilité (pertes détectées)", colour = NULL) +
  coord_equal() + theme_minimal() +
  theme(legend.position = "bottom", legend.direction = "vertical")
ggsave("figures/roc_tentative_finale.png", fig, width = 6, height = 7, dpi = 200)
cat("\nFigure : figures/roc_tentative_finale.png\n")
