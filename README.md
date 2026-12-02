# Projet ANADO – Breast Cancer Wisconsin

Projet d'analyse de données (apprentissage non supervisé et supervisé) – 3ᵉ année ENSEIRB-MATMECA.

## Objectif

Analyser le jeu de données **Breast Cancer Wisconsin** avec les méthodes vues en cours :

1. **Décrire** la structure des données sans utiliser le diagnostic (ACP, clustering).
2. **Prédire** le diagnostic d'une tumeur (maligne / bénigne) à partir des mesures cellulaires, puis **comparer** les méthodes de classification.

## Données

- **569 échantillons** de cellules issues de tumeurs mammaires.
- **30 variables quantitatives** : 10 mesures (radius, texture, perimeter, area, smoothness, compactness, concavity, concave points, symmetry, fractal dimension) × 3 statistiques (`mean`, `se`, `worst`).
- **Cible** : `diagnosis`, avec M = maligne (212) et B = bénigne (357).

**Conventions du projet**
- **M = classe positive** (classe d'intérêt).
- Graine aléatoire fixée : `set.seed(2026)`.
- Les **mêmes 50 découpages apprentissage/test (70 % / 30 %)** sont utilisés par toutes les méthodes supervisées.

## Méthodes

### Non supervisé
| Méthode | Rôle |
|---|---|
| ACP normée | Résumer les 30 variables corrélées, visualiser la séparation M/B (diagnostic en variable supplémentaire) |
| CAH de Ward + k-means | Rechercher des groupes naturels, choisir K (coude, silhouette, gap), comparer les clusters au diagnostic (`catdes`, table de contingence) |

### Supervisé
| Méthode | Hyperparamètre calibré |
|---|---|
| Régression logistique | aucun (choix du seuil de décision via la courbe ROC) |
| LDA (+ QDA si le temps le permet) | aucun |
| KNN (données standardisées sur le train) | `k` par validation croisée 5-folds |
| Forêt aléatoire | `mtry` (erreur OOB), `ntree` |

### Critères de comparaison
- Taux d'erreur test sur les 50 découpages (boxplots)
- Sensibilité (TVP), TFP, précision, F-mesure
- Courbe ROC et AUC

Les hyperparamètres sont **toujours** calibrés sur l'échantillon d'apprentissage uniquement.

## Organisation du dépôt

```
.
├── README.md
├── data/
│   ├── data.csv                 # données brutes
│   ├── data_clean.rda           # données prétraitées (X, Z standardisé, y)
│   └── splits.rda               # les 50 découpages train/test
├── R/
│   ├── 00_pretraitement.R       # chargement, nettoyage, descriptif, standardisation, découpages
│   ├── 01_acp.R                 # ACP normée
│   ├── 02_clustering.R          # CAH de Ward + k-means
│   ├── 03_logistique.R          # régression logistique, seuil, ROC
│   ├── 04_lda_qda.R             # analyses discriminantes
│   ├── 05_knn.R                 # KNN avec choix de k par CV
│   ├── 06_foret.R               # forêt aléatoire, OOB, importance
│   ├── 07_comparaison.R         # boxplots et tableau comparatif
│   └── utils.R                  # fonctions communes (standardisation, évaluation)
├── figures/                     # graphiques exportés
└── rapport/                     # rapport final
```

## Répartition du travail

| Partie | Responsable |
|---|---|
| Prétraitement complet (`00_pretraitement.R`) | Manal |
| ACP normée | Manal |
| Régression logistique (seuil, ROC) | Manal |
| Fonction d'évaluation commune (`utils.R`) | Binôme |
| CAH de Ward + k-means | Binôme |
| LDA / QDA | Binôme |
| KNN-CV | Binôme |
| Forêt aléatoire | Binôme |
| Comparaison finale, synthèse, relecture croisée | Les deux |

**Dépendances entre parties :** le prétraitement (données propres, découpages, fonction de standardisation) doit être livré en premier, car toutes les autres parties en dépendent. Les coordonnées de l'ACP sont ensuite utilisées pour la CAH.

## Étapes

1. Prétraitement et fonction d'évaluation commune
2. ACP, puis CAH + k-means
3. Méthodes supervisées
4. Comparaison, synthèse et rapport

## Prétraitement

Le script `00_pretraitement.R` réalise :
- les vérifications (types, valeurs manquantes, doublons) et la suppression de la colonne `id` ;
- le recodage de `diagnosis` en facteur (M = positif) ;
- les statistiques descriptives et les boxplots par diagnostic ;
- l'analyse des distributions et des valeurs extrêmes (transformation log si justifiée) ;
- la matrice de corrélation ;
- la standardisation (`scale()` pour l'ACP et le clustering, fonction de standardisation train → test pour le KNN) ;
- la génération et la sauvegarde des 50 découpages.

## Installation

Logiciel : **R** (≥ 4.2). Packages utilisés :

```r
install.packages(c("FactoMineR", "factoextra", "cluster", "MASS", "klaR",
                   "caret", "rpart", "rpart.plot", "randomForest", "ROCR", "corrplot"))
```

## Exécution

Lancer les scripts dans l'ordre depuis la racine du projet :

```r
source("R/00_pretraitement.R")
source("R/01_acp.R")
# ...
source("R/07_comparaison.R")
```

Les figures sont enregistrées dans `figures/`.

## Bonnes pratiques

- Ne jamais utiliser l'échantillon test pour choisir un hyperparamètre ou un seuil.
- Standardiser le test avec la moyenne et l'écart-type du **train** (KNN).
- Un script = une partie ; les fonctions partagées vont dans `utils.R`.
- Faire un commit par étape avec un message clair.

## Références

- Cours d'analyse des données, ENSEIRB-MATMECA : ACP, clustering, classification supervisée.
- F. Husson, S. Lê, J. Pagès, *Analyse des données avec R*, PUR.
- W. N. Street, W. H. Wolberg, O. L. Mangasarian (1993), *Nuclear feature extraction for breast tumor diagnosis*.