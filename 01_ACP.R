###########################################################################
# 01_acp.R – Projet ANADO : Breast Cancer Wisconsin
# Étape 2 : ACP normée des 30 variables (diagnostic en variable supplémentaire)
#
# À lancer depuis la racine du projet :  source("R/01_acp.R")
# Pré-requis : avoir lancé R/00_pretraitement.R (data/data_clean.rda)
# Sorties :
#   data/acp.rda            -> coord_acp (coordonnées des individus sur les K premiers axes),
#                              K_AXES, y  : pour la CAH / k-means du binôme
#   resultats/acp_*.csv     -> valeurs propres, corrélations, contributions
#   figures/ACP/acp_*.png       -> éboulis, cercles des corrélations, plans des individus
###########################################################################

library(FactoMineR)
library(factoextra)   # graphiques de l'ACP (basés sur ggplot2)
library(ggplot2)

load("data/data_clean.rda")   # df, X, X_brut, Z, y
dir.create("figures",   showWarnings = FALSE)
dir.create("figures/ACP",   showWarnings = FALSE)
dir.create("resultats", showWarnings = FALSE)

couleurs <- c(B = "steelblue", M = "tomato")
sauver <- function(graphique, fichier, largeur = 8, hauteur = 6) {
  ggsave(file.path("figures/ACP", fichier), graphique, width = largeur, height = hauteur, dpi = 150)
}

###########################################################################
# 1. ACP normée
###########################################################################
# - scale.unit = TRUE : ACP NORMÉE (indispensable : écarts-types de 0.003 à 569)
#   -> on donne X (non standardisé) : PCA() centre et réduit elle-même.
# - quali.sup = 1     : diagnosis en variable qualitative SUPPLÉMENTAIRE :
#   elle ne participe pas au calcul des axes, on la projette après coup.
don_acp <- data.frame(diagnosis = y, X)
res <- PCA(don_acp, scale.unit = TRUE, ncp = 10, quali.sup = 1, graph = FALSE)

###########################################################################
# 2. Valeurs propres : combien d'axes garder ?
###########################################################################
eig <- res$eig
colnames(eig) <- c("valeur_propre", "pct_inertie", "pct_inertie_cumule")
print(round(head(eig, 10), 2))
write.csv(round(eig, 4), "resultats/acp_valeurs_propres.csv")

# Somme des valeurs propres = nombre de variables (ACP normée) : vérification
cat("Somme des valeurs propres :", round(sum(eig[, 1]), 2), "(= 30 attendu)\n")

# Critères de choix du nombre d'axes
k_kaiser <- sum(eig[, "valeur_propre"] > 1)            # critère de Kaiser : lambda > 1
k_80     <- which(eig[, "pct_inertie_cumule"] >= 80)[1] # 80 % d'inertie expliquée
cat("Critère de Kaiser (valeur propre > 1) :", k_kaiser, "axes\n")
cat("Nombre d'axes pour 80 % d'inertie     :", k_80, "axes\n")
cat("Inertie des 2 premiers axes :", round(eig[2, "pct_inertie_cumule"], 1), "%\n")

# Éboulis des valeurs propres (règle du coude)
g <- fviz_eig(res, addlabels = TRUE, ncp = 10,
              main = "Éboulis des valeurs propres (% d'inertie)")
sauver(g, "acp_eboulis.png")

# Nombre d'axes retenus pour la suite (modifiable après lecture de l'éboulis)
K_AXES <- k_kaiser

###########################################################################
# 3. Étude des variables
###########################################################################
# Corrélations variables / axes (= coordonnées des variables en ACP normée)
cor_var <- round(res$var$coord[, 1:5], 3)
write.csv(cor_var, "resultats/acp_correlations_variables.csv")

# Contributions des variables aux axes (en %)
contrib_var <- round(res$var$contrib[, 1:5], 2)
write.csv(contrib_var, "resultats/acp_contributions_variables.csv")

# Qualité de représentation (cos2) sur le plan 1-2
cos2_12 <- res$var$cos2[, 1] + res$var$cos2[, 2]
cat("\nVariables les MOINS bien représentées sur le plan 1-2 (cos2) :\n")
print(round(sort(cos2_12)[1:8], 2))

# Cercles des corrélations (couleur = contribution)
for (ax in list(c(1, 2), c(1, 3), c(2, 3))) {
  g <- fviz_pca_var(res, axes = ax, col.var = "contrib", repel = TRUE,
                    gradient.cols = c("grey70", "orange", "red3"),
                    title = sprintf("Cercle des corrélations – axes %d et %d", ax[1], ax[2]))
  sauver(g, sprintf("acp_cercle_%d%d.png", ax[1], ax[2]), 9, 8)
}

# Variables qui contribuent le plus aux axes 1, 2 et 3
for (a in 1:3) {
  g <- fviz_contrib(res, choice = "var", axes = a, top = 15,
                    title = sprintf("Contributions des variables à l'axe %d", a))
  sauver(g, sprintf("acp_contrib_axe%d.png", a), 9, 5)
}

# Description automatique des axes : variables significativement corrélées
desc_axes <- dimdesc(res, axes = 1:3, proba = 0.05)
cat("\nAxe 1 – variables les plus corrélées :\n");   print(head(desc_axes$Dim.1$quanti, 10))
cat("\nAxe 2 – variables (positives puis négatives) :\n")
print(head(desc_axes$Dim.2$quanti, 5)); print(tail(desc_axes$Dim.2$quanti, 5))
cat("\nAxe 3 – variables les plus corrélées :\n");   print(head(desc_axes$Dim.3$quanti, 6))

###########################################################################
# 4. Étude des individus et lien avec le diagnostic
###########################################################################
# Plans des individus colorés par diagnostic (variable supplémentaire)
for (ax in list(c(1, 2), c(1, 3) ,c(2,3))) {
  g <- fviz_pca_ind(res, axes = ax, habillage = 1, addEllipses = TRUE,
                    ellipse.level = 0.95, label = "none", palette = couleurs,
                    title = sprintf("Individus – axes %d et %d (couleur = diagnostic)",
                                    ax[1], ax[2]))
  sauver(g, sprintf("acp_individus_%d%d.png", ax[1], ax[2]))
}

# Biplot (individus + variables les plus contributives)
g <- fviz_pca_biplot(res, habillage = 1, label = "var", palette = couleurs,
                     select.var = list(contrib = 10), repel = TRUE, alpha.ind = 0.5,
                     title = "Biplot – axes 1 et 2 (10 variables les plus contributives)")
sauver(g, "acp_biplot.png", 9, 7)

# Position des modalités B et M sur les axes + valeurs-test
# |v.test| > 2 : la modalité est significativement éloignée du centre sur cet axe
cat("\nCoordonnées des modalités B et M :\n");  print(round(res$quali.sup$coord[, 1:3], 2))
cat("\nValeurs-test des modalités B et M :\n"); print(round(res$quali.sup$v.test[, 1:3], 2))

# Lien entre chaque axe et le diagnostic (R² = part de variance de l'axe expliquée par diagnosis)
cat("\nLien axe / diagnostic (R² et p-value) :\n")
for (a in 1:3) {
  cat(sprintf("  Axe %d : ", a))
  print(round(desc_axes[[a]]$quali, 4))
}

# Distribution de l'axe 1 selon le diagnostic
coord <- res$ind$coord
png("figures/ACP/acp_axe1_diagnostic.png", width = 700, height = 500)
boxplot(coord[, 1] ~ y, col = couleurs, xlab = "", ylab = "Coordonnée sur l'axe 1",
        main = "Axe 1 de l'ACP selon le diagnostic")
abline(h = 0, lty = 2)
dev.off()
cat("\nPart des M avec une coordonnée > 0 sur l'axe 1 :", round(mean(coord[y == "M", 1] > 0), 3), "\n")
cat("Part des B avec une coordonnée < 0 sur l'axe 1 :", round(mean(coord[y == "B", 1] < 0), 3), "\n")

# Individus les plus extrêmes sur l'axe 1 (et leur diagnostic)
extremes <- order(abs(coord[, 1]), decreasing = TRUE)[1:10]
cat("\nIndividus les plus extrêmes sur l'axe 1 :\n")
print(data.frame(individu = extremes, axe1 = round(coord[extremes, 1], 2),
                 diagnostic = y[extremes]))

###########################################################################
# 5. Sauvegarde pour la suite (CAH / k-means du binôme)
###########################################################################
coord_acp <- coord[, 1:K_AXES]
save(coord_acp, K_AXES, y, file = "data/acp.rda")
save(res, file = "resultats/acp_resultat.rda")

cat("\n========================= ACP terminée =========================\n")
cat("Axes retenus :", K_AXES, "(", round(eig[K_AXES, "pct_inertie_cumule"], 1),
    "% d'inertie )\n")
cat("data/acp.rda : coord_acp (", nrow(coord_acp), "x", ncol(coord_acp), "), K_AXES, y\n")
cat("Figures dans figures/acp_*.png, tableaux dans resultats/acp_*.csv\n")