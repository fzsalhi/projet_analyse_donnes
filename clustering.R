# Clustering - Données Breast Cancer Wisconsin


# Packages utilisés dans la suite
library("FactoMineR")
library("cluster") # calcul de la silhouette

# Enregistrer chaque graphique dans un fichier PNG séparé
dossier_fig <- "figures/clustering"
dir.create(dossier_fig, recursive = TRUE, showWarnings = FALSE)
ouvrir_png <- function(nom, largeur = 1200, hauteur = 900) {
  png(file.path(dossier_fig, nom), width = largeur, height = hauteur, res = 110)
}
# Afficher tous les noms, même lorsque plusieurs variables sont proches
options(ggrepel.max.overlaps = Inf)

# 1. Charger les données et les afficher
# Données préparées dans 00_pretraitement.R
# X contient les 30 variables quantitatives, sans le diagnostic.
load("data/data_clean.rda")
n <- nrow(X) # nombre d'observations
p <- ncol(X) # nombre de variables
head(X)

# 2. Calculer la moyenne et l'écart-type de chacune des variables
moy <- apply(X, 2, mean)
sigma <- apply(X, 2, sd) * sqrt((n - 1) / n) # écart-type non corrigé

# 3. Standardiser les données
# Création des données centrées ...
Y <- sweep(X, 2, moy, "-")
# ... et réduites
Z <- sweep(Y, 2, sigma, "/")

# 4. Fixer le nombre de clusters souhaité
# Valeur du TP, à adapter après analyse des résultats.
K <- 5

# 5. Appliquer l'algorithme des kmeans sur les données standardisées
set.seed(2026)
km <- kmeans(Z, centers = K, nstart = 50)
km$cluster # la partition
table(km$cluster) # effectifs des classes
km$withinss # inertie de chaque classe (within sum of squares)
km$betweenss # inertie inter-classe (between sum of squares)
km$totss # inertie totale (total sum of squares)
sum(km$withinss) + km$betweenss # inertie totale = intra + inter
100 * km$betweenss / km$totss # pourcentage d'inertie expliquée
# Vérifier que ce pourcentage augmente quand K augmente.

# 6. La partition est une nouvelle variable qualitative
part <- as.factor(km$cluster)
levels(part) <- paste("cluster", 1:K, sep = "")
Xplus <- data.frame(X, part)
head(Xplus)

# 7. Interpréter la partition sur le plan de l'ACP et avec la fonction catdes
# L'ACP normée n'est pas refaite ici : on réutilise celle de la partie ACP
# (R/01_acp.R), enregistrée dans resultats/acp_resultat.rda (objet res).
# Pour les valeurs propres, l'interprétation des axes et le cercle des
# corrélations, voir la partie ACP.
env_acp <- new.env()
load("resultats/acp_resultat.rda", envir = env_acp)
res_acp <- env_acp$res
round(res_acp$eig[1:3, ], 2) # rappel : axe 1 = 44.3 %, axe 2 = 19 %

# Figure individus colorés par cluster, sur le plan 1-2 de la partie ACP
coord12 <- res_acp$ind$coord[, 1:2]
ouvrir_png("01_acp_individus_clusters.png")
plot(coord12, col = as.integer(part), pch = 19, cex = 0.6, asp = 1,
     xlab = paste0("Axe 1 (", round(res_acp$eig[1, 2], 2), " %)"),
     ylab = paste0("Axe 2 (", round(res_acp$eig[2, 2], 2), " %)"),
     main = sprintf("Kmeans (K = %d) projetés sur le plan 1-2 de l'ACP", K))
abline(h = 0, v = 0, lty = 2, col = "grey75")
legend("topleft", legend = levels(part), col = seq_len(K), pch = 19, bty = "n", cex = 0.85)
dev.off()

# Interprétation des classes avec la fonction catdes
des <- catdes(Xplus, num.var = p + 1)
des$quanti$cluster1
des$quanti$cluster2
des$quanti # résultats pour toutes les classes
# v.test positif : moyenne de la classe supérieure à la moyenne globale.
# v.test négatif : moyenne de la classe inférieure à la moyenne globale.
# Les p-values sur les variables utilisées pour créer les classes sont descriptives.

# 8. Appliquer la CAH de Ward sur les données standardisées
D <- dist(Z)
tree <- hclust(D^2 / (2 * n), method = "ward.D")
ouvrir_png("03_dendrogramme_ward.png", 1400, 800)
plot(tree, labels = FALSE, hang = -1, main = "Dendrogramme de Ward",
     xlab = "", sub = "")
dev.off()
tree$height
sum(tree$height) # inertie totale, égale à p = 30

# 9. Partition en K classes de Ward et comparaison avec les kmeans
ouvrir_png(sprintf("04_dendrogramme_ward_K%d.png", K), 1400, 800)
plot(tree, labels = FALSE, hang = -1, main = sprintf("Dendrogramme de Ward : %d classes", K),
     sub = "", xlab = "")
rect.hclust(tree, k = K)
dev.off()
part_ward <- cutree(tree, k = K)

table(part_ward) # effectifs des classes de la partition de Ward
table(km$cluster) # effectifs des classes de la partition des kmeans
table(part_ward, km$cluster) # tableau de contingence entre les deux partitions
# Les numéros des classes peuvent changer d'une méthode à l'autre.

W <- sum(tree$height[1:(n - K)]) # inertie intra-classe de la partition de Ward
inertie_totale <- sum(tree$height)
100 * (1 - W / inertie_totale) # pourcentage expliqué par Ward
100 * km$betweenss / km$totss # pourcentage expliqué par les kmeans

# 10. Combiner Ward et kmeans
# 1. Calculer les centres des K classes de Ward
sp <- split(as.data.frame(Z), part_ward)
centres_ward <- t(sapply(sp, colMeans))
# 2. Appliquer les kmeans en partant des centres des classes de Ward
km_ward <- kmeans(Z, centers = centres_ward) # pas besoin de nstart !
table(part_ward, km_ward$cluster) # comparaison avant et après les kmeans
100 * km_ward$betweenss / km_ward$totss # pourcentage d'inertie expliquée
# Ce pourcentage est supérieur ou égal à celui de la partition de Ward.

# 11. Tableau comparatif des trois partitions
# Les kmeans utilisent des poids de 1 et Ward des poids de 1/n.
# Diviser les sommes de carrés des kmeans par n pour comparer les inerties.
comparaison <- data.frame(
  methode = c("Ward", "Kmeans", "Ward + Kmeans"),
  nombre_groupes = c(length(table(part_ward)), length(table(km$cluster)),
                     length(table(km_ward$cluster))),
  inertie_intra = c(W, km$tot.withinss / n, km_ward$tot.withinss / n),
  inertie_inter = c(inertie_totale - W, km$betweenss / n, km_ward$betweenss / n),
  pourcentage_explique = 100 * c(1 - W / inertie_totale,
                                 km$betweenss / km$totss,
                                 km_ward$betweenss / km_ward$totss)
)
comparaison
# À K identique, la meilleure partition pour ce critère possède l'inertie
# intra-classe la plus faible et l'inertie inter-classe la plus élevée.

# 12. Comparer les critères pour plusieurs nombres de groupes
K_grille <- 2:5
criteres <- data.frame(K = K_grille, intra_cah = NA_real_, intra_kmeans = NA_real_,
                       inter_cah = NA_real_, inter_kmeans = NA_real_,
                       silhouette_cah = NA_real_, silhouette_kmeans = NA_real_)

for (i in seq_along(K_grille)) {
  k <- K_grille[i]
  partition_ward <- cutree(tree, k = k)
  set.seed(2026)
  essai <- kmeans(Z, centers = k, nstart = 50)

  # Utiliser les mêmes poids de 1/n pour les deux méthodes.
  criteres$intra_cah[i] <- sum(tree$height[seq_len(n - k)])
  criteres$intra_kmeans[i] <- essai$tot.withinss / n
  criteres$inter_cah[i] <- inertie_totale - criteres$intra_cah[i]
  criteres$inter_kmeans[i] <- essai$betweenss / n
  criteres$silhouette_cah[i] <- mean(silhouette(partition_ward, D)[, "sil_width"])
  criteres$silhouette_kmeans[i] <- mean(silhouette(essai$cluster, D)[, "sil_width"])
}

# Une seule image avec les trois graphiques
ouvrir_png("05_choix_nombre_groupes.png", 1800, 700)
par(mfrow = c(1, 3), oma = c(2, 0, 3, 0), mar = c(4, 4, 3, 1))
matplot(c(1, K_grille), rbind(c(inertie_totale, inertie_totale),
        cbind(criteres$intra_cah, criteres$intra_kmeans)),
        type = "b", pch = c(1, 19), lty = 1, col = c("blue", "red"),
        xlab = "Nombre de groupes K", ylab = "Inertie intra-classe", main = "Règle du coude")
legend("topright", c("CAH de Ward", "Kmeans"), col = c("blue", "red"),
       pch = c(1, 19), lty = 1, bty = "n", cex = 0.8)

matplot(c(1, K_grille), rbind(c(0, 0),
        100 * cbind(criteres$inter_cah, criteres$inter_kmeans) / inertie_totale),
        type = "b", pch = c(1, 19), lty = 1, col = c("blue", "red"),
        xlab = "Nombre de groupes K", ylab = "Inertie expliquée (%)",
        main = "Inertie inter / inertie totale")

matplot(K_grille, cbind(criteres$silhouette_cah, criteres$silhouette_kmeans),
        type = "b", pch = c(1, 19), lty = 1, col = c("blue", "red"),
        xlab = "Nombre de groupes K", ylab = "Silhouette moyenne",
        main = "Homogénéité et séparation", xaxt = "n")
axis(1, at = K_grille)
mtext("Comparaison de la CAH de Ward et des kmeans", outer = TRUE, side = 3, line = 1, font = 2)
dev.off()

# 13. Visualiser les groupes des kmeans pour K = 2 et K = 3
# Calculer les groupes avec les 30 variables standardisées.
set.seed(2026)
km2 <- kmeans(Z, centers = 2, nstart = 50)
set.seed(2026)
km3 <- kmeans(Z, centers = 3, nstart = 50)

# Projeter les deux partitions sur les mêmes axes 1 et 2 de l'ACP.
coord_acp <- res_acp$ind$coord[, 1:2] # coordonnées de la partie ACP
couleurs <- c("steelblue", "tomato", "darkgreen")
ouvrir_png("06_kmeans_K2_K3_plan_acp.png", 1600, 800)
par(mfrow = c(1, 2), oma = c(1, 0, 3, 0), mar = c(4, 4, 3, 1))
for (k_acp in 2:3) {
  groupes <- if (k_acp == 2) km2$cluster else km3$cluster
  plot(coord_acp, col = couleurs[groupes], pch = 19, cex = 0.6, asp = 1,
       xlim = range(coord_acp[, 1]), ylim = range(coord_acp[, 2]),
       xlab = paste0("Axe 1 (", round(res_acp$eig[1, 2], 2), " %)"),
       ylab = paste0("Axe 2 (", round(res_acp$eig[2, 2], 2), " %)"),
       main = paste("Kmeans : K =", k_acp))
  abline(h = 0, v = 0, lty = 2, col = "grey75")
  legend("topleft", legend = paste0("cluster", 1:k_acp),
         col = couleurs[1:k_acp], pch = 19, bty = "n", cex = 0.85)
}
mtext("Comparaison des groupes sur le même plan de l'ACP", outer = TRUE, side = 3, line = 1, font = 2)
dev.off()

# 14. Visualiser les groupes des kmeans pour K = 4 et K = 5
set.seed(2026)
km4 <- kmeans(Z, centers = 4, nstart = 50)
km5 <- km # résultat à cinq groupes déjà calculé au début

couleurs <- c("steelblue", "tomato", "darkgreen", "purple", "orange3")
ouvrir_png("07_kmeans_K4_K5_plan_acp.png", 1600, 800)
par(mfrow = c(1, 2), oma = c(1, 0, 3, 0), mar = c(4, 4, 3, 1))
for (k_acp in 4:5) {
  groupes <- if (k_acp == 4) km4$cluster else km5$cluster
  plot(coord_acp, col = couleurs[groupes], pch = 19, cex = 0.6, asp = 1,
       xlim = range(coord_acp[, 1]), ylim = range(coord_acp[, 2]),
       xlab = paste0("Axe 1 (", round(res_acp$eig[1, 2], 2), " %)"),
       ylab = paste0("Axe 2 (", round(res_acp$eig[2, 2], 2), " %)"),
       main = paste("Kmeans : K =", k_acp))
  abline(h = 0, v = 0, lty = 2, col = "grey75")
  legend("topleft", legend = paste0("cluster", 1:k_acp),
         col = couleurs[1:k_acp], pch = 19, bty = "n", cex = 0.85)
}
mtext("Comparaison des groupes sur le même plan de l'ACP", outer = TRUE, side = 3, line = 1, font = 2)
dev.off()

# 15. Comparer les trois groupes des kmeans au diagnostic B/M
# K = 3 distingue des profils de taille et de forme interprétables.
# Le diagnostic est ajouté après le clustering, comme variable illustrative.
groupe_diagnostic <- factor(km3$cluster, levels = 1:3,
                            labels = paste0("cluster", 1:3))
diagnostic_groupes <- table(groupe = groupe_diagnostic, diagnostic = y)
pourcentages_diagnostic <- 100 * prop.table(diagnostic_groupes, margin = 1)
diagnostic_groupes
round(pourcentages_diagnostic, 1)

ouvrir_png("08_kmeans_K3_diagnostic.png", 1200, 900)
par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), mar = c(5, 4, 4, 2))
positions <- barplot(t(pourcentages_diagnostic), col = c("steelblue", "tomato"),
                     ylim = c(0, 100), xlim = c(0, 5.6),
                     xlab = "Groupe des kmeans", ylab = "Pourcentage dans le groupe",
                     main = "Kmeans : K = 3, composition des groupes selon le diagnostic",
                     legend.text = c("B : bénin", "M : malin"),
                     args.legend = list(x = "topright", bty = "n"))
text(positions, 103, labels = paste0("n = ", rowSums(diagnostic_groupes)), xpd = TRUE)
for (j in 1:3) {
  b <- pourcentages_diagnostic[j, "B"]
  m <- pourcentages_diagnostic[j, "M"]
  if (b > 0) text(positions[j], b / 2, labels = paste0(round(b, 1), " %"), col = "white")
  if (m > 0) text(positions[j], b + m / 2, labels = paste0(round(m, 1), " %"), col = "black")
}
mtext("Les groupes sont construits avec les 30 mesures ; le diagnostic sert ensuite à les décrire.",
      side = 1, line = 4, cex = 0.8)

dev.off()

cat("Graphiques enregistrés dans", dossier_fig, ":\n")
print(list.files(dossier_fig))