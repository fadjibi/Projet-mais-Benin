# =============================================================================
# 03_meilleur_indice.R  —  Semaine 3 du plan : quel indice suit le mieux les pertes ?
#
# Entrée  : data/processed/panel.csv (créé par 02_indices_pertes.R)
# Sorties : tableau Spearman / taux de détection affiché et enregistré dans
#           data/processed/tableau_indices.csv ; copule de Clayton sur le
#           meilleur indice.
# =============================================================================

library(dplyr)
library(readr)
library(copula)

panel <- read_csv("data/processed/panel.csv", show_col_types = FALSE)

# --- 1. Corrélation de Spearman entre chaque indice et r ---------------------
spearman <- sapply(c("I1", "I2", "I3"),
                   function(i) cor(panel[[i]], panel$r, method = "spearman"))

# --- 2. Taux de détection ----------------------------------------------------
# Parmi les années de perte, part où l'indice est dans ses 20 % les plus bas.
# Les 20 % sont pris cellule par cellule (climat local) : les 7 années sur 36
# où l'indice est le plus bas. I3 est un nombre entier de jours avec beaucoup
# d'ex aequo ; on les départage au hasard pour que chaque indice signale
# exactement le même nombre d'années, sinon la comparaison serait faussée.
set.seed(123)
panel <- panel |>
  group_by(cell_id) |>
  mutate(across(c(I1, I2, I3),
                ~ as.integer(rank(.x, ties.method = "random") <= round(0.20 * n())),
                .names = "bas_{.col}")) |>
  ungroup()

pertes <- filter(panel, perte == 1)
detection <- c(I1 = mean(pertes$bas_I1),
               I2 = mean(pertes$bas_I2),
               I3 = mean(pertes$bas_I3))

tableau <- data.frame(
  indice            = c("I1 cumul de la saison",
                        "I2 cumul pendant la floraison",
                        "I3 séquence sèche"),
  spearman          = round(spearman, 3),
  taux_detection_pc = round(100 * detection, 1))

cat("Années de perte :", nrow(pertes), "sur", nrow(panel), "\n")
cat("(Un indice sans aucun lien détecterait environ 20 % des pertes.)\n\n")
print(tableau, row.names = FALSE)
write_csv(tableau, "data/processed/tableau_indices.csv")

# --- 3. Meilleur indice ------------------------------------------------------
# Critère principal : le taux de détection (c'est ce qui compte pour une
# assurance). Mais deux taux proches peuvent ne différer que par le hasard.
# On compare donc les deux meilleurs avec un test de McNemar (mêmes années de
# perte, détectées ou non par chaque indice). Si la différence n'est pas
# significative (p > 0,05), on départage avec la corrélation de Spearman.
ordre <- names(sort(detection, decreasing = TRUE))
a <- ordre[1]; b <- ordre[2]
test <- mcnemar.test(table(factor(pertes[[paste0("bas_", a)]], 0:1),
                           factor(pertes[[paste0("bas_", b)]], 0:1)))
cat("\nMcNemar", a, "contre", b, ": p =", signif(test$p.value, 3), "\n")

meilleur <- if (test$p.value > 0.05) {
  cat("Taux de détection non distinguables : on départage par Spearman.\n")
  names(which.max(spearman))
} else a
cat("Meilleur indice :", meilleur, "\n")

# --- 4. Copule de Clayton sur le meilleur indice -----------------------------
# Pseudo-observations (rangs ramenés dans ]0,1[) de l'indice et de r.
# Les deux variables vont dans le même sens (« bas = mauvais »), donc une
# dépendance dans la queue basse = les mauvaises années de pluie tombent
# en même temps que les mauvaises années de rendement.
u <- pobs(cbind(panel[[meilleur]], panel$r))

fit <- tryCatch(
  fitCopula(claytonCopula(dim = 2), u, method = "mpl"),
  error = function(e) {
    message("mpl a échoué (", conditionMessage(e), "), on passe à itau.")
    fitCopula(claytonCopula(dim = 2), u, method = "itau")
  })
theta  <- unname(coef(fit)[1])
lambda <- if (theta > 0) 2^(-1 / theta) else 0

# Contrôle sans package : inversion du tau de Kendall, theta = 2 tau / (1 - tau)
tau         <- cor(panel[[meilleur]], panel$r, method = "kendall")
theta_kendall <- 2 * tau / (1 - tau)

cat("\n=== Copule de Clayton (", meilleur, "et r ) ===\n")
print(summary(fit))
cat("theta estimé                   :", round(theta, 3), "\n")
cat("theta par le tau de Kendall    :", round(theta_kendall, 3), "(contrôle)\n")
cat("Dépendance de queue basse lambda = 2^(-1/theta) :", round(lambda, 3), "\n")
