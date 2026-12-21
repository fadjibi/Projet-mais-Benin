# Pertes de maïs au Bénin : indice de pluie et apprentissage automatique

Projet personnel. Peut-on prédire les mauvaises années de maïs au nord du Bénin
à partir de la pluie satellite, et l'apprentissage automatique fait-il mieux
qu'un indice de pluie simple, du point de vue de l'assurance indicielle
(risque de base) ?

**Données** (non versionnées, à télécharger avec le script 01) : rendements GDHY,
pluie CHIRPS v2.0, températures NASA POWER ; 39 cellules de 0,5° au-dessus de
9° N, 1982-2016.

**Résultat principal.** Le cumul de pluie de juin à septembre (I1) détecte les
pertes avec une AUC de 0,66. Les modèles d'apprentissage atteignent 0,70 à 0,71
et détectent surtout mieux les pertes des années de pluie normale, mais le gain
n'est pas établi statistiquement avec 35 années.

## Scripts (à lancer dans l'ordre, depuis la racine du projet)

| Script | Rôle |
|---|---|
| `01_download_and_clip.R` | téléchargement et découpage de GDHY et CHIRPS |
| `02_indices_pertes.R` | tendance, pertes, indices I1, I2, I3 |
| `03_meilleur_indice.R` | choix de l'indice (Spearman, McNemar), copule de Clayton |
| `modele_pluie_disjointe.R` | modèle mixte pluie floraison / hors floraison |
| `04_apprentissage.R` | premier apprentissage (validation par année) |
| `05_temperatures.R` | températures NASA POWER |
| `06_variables.R` | variables météo enrichies |
| `07_apprentissage_avance.R` | vague exploratoire (elastic net, forêt, xgboost) |
| `08_extremes_incertitude.R` | pertes sévères, calibration, bootstrap par année |
| `09_conforme_desequilibre.R` | prédiction conforme, pondération des classes |
| `10_tentative_finale.R` | vague confirmatoire, protocole fixé d'avance |
| `11_figures_rapport.R`, `12_figures_synthese.R` | figures du rapport |
| `outils_ml.R` | fonctions communes à 07 et 09 |

Exemple : `source("scripts/02_indices_pertes.R")`

## Rapport

`rapport/rapport.tex` (rapport complet) et `rapport/presentation.tex` (Beamer),
compilés avec pdflatex depuis le dossier `rapport/`. Les figures sont dans `figures/`.
