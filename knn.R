# Classification - KNN et validation croisée sur les données Breast Cancer
# Depuis le terminal de VS Code :
# Rscript -e 'source("knn.R", print.eval = TRUE)'
# Chaque graphique est enregistré dans un PNG séparé, dans figures/knn/.

# Packages utilisés dans la suite
Sys.setenv(TZ = "Europe/Paris")
library(caret) # pour la fonction knn3, comme dans le TP
library(ROCR) # pour la courbe ROC et l'AUC
source("utils.R") # standardisation et critères communs au projet

# 1. Charger les données et les découpages apprentissage/test
load("data/data_clean.rda") # X : 30 mesures ; y : diagnostic B/M ; df : les deux
load("data/splits.rda") # les 50 découpages communs aux méthodes du projet
n <- nrow(X)
p <- ncol(X)
B <- length(splits) # nombre de découpages apprentissage/test
grillek <- seq(from = 1, to = 60, by = 2) # nombres de voisins à comparer
nfolds <- 5 # nombre de parties de la validation croisée
B_CV <- 3 # répéter trois fois la validation croisée, comme à la fin du TP
methodes <- c("KNN-1", "KNN-11", "KNN-CV")
dir.create("resultats", showWarnings = FALSE)
dossier_fig <- "figures/knn"
dir.create(dossier_fig, recursive = TRUE, showWarnings = FALSE)
ouvrir_png <- function(nom, largeur = 1200, hauteur = 900) {
  png(file.path(dossier_fig, nom), width = largeur, height = hauteur, res = 110)
}

# 2. Choisir le nombre de voisins par validation croisée
# Cette fonction reprend le principe de knnCV du TP.
# Les plis sont stratifiés : ils conservent les proportions de B et de M.
# Pour chaque répétition, les mêmes plis sont utilisés pour tous les k.
knnCV <- function(Xtrain, ytrain, grillek, nfolds = 5, B = 3) {
  erreurs <- matrix(0, nrow = B, ncol = length(grillek))
  partitions_cv <- vector("list", B)

  for (r in 1:B) {
    plis <- integer(length(ytrain))
    for (classe in levels(ytrain)) {
      indices <- which(ytrain == classe)
      plis[indices] <- sample(rep(1:nfolds, length.out = length(indices)))
    }
    partitions_cv[[r]] <- plis

    for (j in 1:nfolds) {
      tr <- which(plis != j)
      va <- which(plis == j)
      # Moyennes et écarts-types calculés sur l'apprentissage de ce pli.
      z <- standardiser_train_test(Xtrain[tr, , drop = FALSE], Xtrain[va, , drop = FALSE])
      for (i in seq_along(grillek)) {
        g <- knn3(x = as.matrix(z$train), y = ytrain[tr], k = grillek[i])
        ypred <- predict(g, newdata = z$test, type = "class")
        erreurs[r, i] <- erreurs[r, i] + sum(ypred != ytrain[va])
      }
    }
  }
  erreurs <- erreurs / nrow(Xtrain)
  erreur_moyenne <- colMeans(erreurs)
  # Premier minimum : plus petit k en cas d'égalité dans la grille croissante.
  k_choisi <- grillek[which.min(erreur_moyenne)]
  list(k = k_choisi, erreur = erreur_moyenne, repetitions = erreurs,
       plis = partitions_cv)
}

# 3. Apprendre et évaluer les trois méthodes sur les mêmes découpages
# Le choix de k se fait sur le train de chaque découpage, pas sur tout df.
test_error <- TVP <- AUC <- matrix(NA_real_, nrow = B, ncol = length(methodes))
colnames(test_error) <- colnames(TVP) <- colnames(AUC) <- methodes
choix_k <- data.frame(decoupage = 1:B, k = NA_integer_, erreur_cv = NA_real_)
res_knn <- NULL

for (b in 1:B) {
  set.seed(SEED + b)
  tr <- splits[[b]]
  te <- setdiff(1:n, tr)
  Xtrain <- X[tr, , drop = FALSE]
  Xtest <- X[te, , drop = FALSE]
  ytrain <- y[tr]
  ytrue <- y[te]

  cv <- knnCV(Xtrain, ytrain, grillek, nfolds = nfolds, B = B_CV)
  choix_k$k[b] <- cv$k
  choix_k$erreur_cv[b] <- min(cv$erreur)

  # Standardiser avec tout le train, puis appliquer ces valeurs au test.
  # Z du clustering utilise toute la base : on recalcule ici la standardisation.
  z <- standardiser_train_test(Xtrain, Xtest)
  apprentissage <- data.frame(diagnosis = ytrain, z$train)
  nombres_voisins <- c(1, 11, cv$k)

  if (b == 1) {
    premier <- list(tr = tr, te = te, Xtrain = Xtrain, Xtest = Xtest,
                    ytrain = ytrain, ytrue = ytrue, cv = cv,
                    modeles = list(), predictions = list(), scores = list())
  }

  for (i in seq_along(methodes)) {
    # Apprentissage de la fonction de classification, comme dans le TP
    g <- knn3(diagnosis ~ ., data = apprentissage, k = nombres_voisins[i])
    ypred <- predict(g, newdata = z$test, type = "class")
    score <- predict(g, newdata = z$test, type = "prob")[, "M"]
    criteres <- evaluer(ytrue, ypred = ypred, score = score)
    test_error[b, i] <- criteres["erreur"]
    TVP[b, i] <- criteres["TVP"]
    AUC[b, i] <- criteres["AUC"]
    res_knn <- ajouter_resultat(res_knn, methodes[i], b, criteres)

    if (b == 1) {
      premier$modeles[[methodes[i]]] <- g
      premier$predictions[[methodes[i]]] <- ypred
      premier$scores[[methodes[i]]] <- score
    }
  }
  cat("Découpage", b, "/", B, "| k choisi =", cv$k,
      "| erreur test KNN-CV =", round(test_error[b, "KNN-CV"], 4), "\n")
}

resume_knn <- resumer_resultats(res_knn)
print(resume_knn, digits = 4)
print(table(choix_k$k))

# Sauvegarder les résultats pour la comparaison ultérieure avec la forêt
save(res_knn, test_error, TVP, AUC, choix_k, premier, resume_knn,
     grillek, nfolds, B_CV, B, SEED, methodes, n, p, y,
     file = "resultats/res_knn.rda")

# 4. Générer les graphiques des analyses (un PNG par graphique)
couleurs_methodes <- c("grey40", "steelblue", "tomato")

# Présentation de l'objectif et du protocole
ouvrir_png("01_protocole.png")
par(mar = c(2, 2, 4, 1))
plot.new()
title(main = "KNN : prédire le diagnostic B ou M")
texte <- c(
  paste(n, "prélèvements,", p, "variables quantitatives."),
  paste("Diagnostic connu :", sum(y == "B"), "bénins (B) et", sum(y == "M"), "malins (M)."),
  "",
  "On compare KNN-1, KNN-11 et KNN-CV.",
  "Les voisins sont recherchés dans les 30 variables standardisées.",
  "M est la classe positive pour la sensibilité et la courbe ROC.",
  "",
  paste(B, "découpages apprentissage/test communs au projet."),
  paste("Découpage 1 :", length(premier$tr), "observations d'apprentissage et", length(premier$te), "de test."),
  paste("Dans chaque train : CV à", nfolds, "parties, répétée", B_CV, "fois."),
  paste("Grille :", min(grillek), "à", max(grillek), "voisins, par pas de 2."),
  "Les mêmes plis servent à comparer les différents k.",
  "La standardisation est recalculée dans chaque pli, puis sur le train complet.",
  "Le test est utilisé après le choix de k, pour évaluer la prédiction.",
  "",
  "Les graphiques du premier découpage illustrent le fonctionnement du modèle.",
  paste("Les boxplots et le bilan résument les", B, "découpages.")
)
text(0.03, 0.94, paste(texte, collapse = "\n"), adj = c(0, 1), cex = 1)

dev.off()

# 5. Choisir k : erreur de validation croisée du premier train
ouvrir_png("02_choix_k_validation_croisee.png")
par(mar = c(5, 5, 4, 2))
matplot(grillek, t(premier$cv$repetitions), type = "l", lty = 1,
        col = rep("grey75", B_CV), xlab = "Nombre de voisins k",
        ylab = "Erreur de validation croisée", main = "Choix de k sur l'apprentissage du découpage 1")
lines(grillek, premier$cv$erreur, type = "b", pch = 19, col = "steelblue", lwd = 2)
abline(v = premier$cv$k, col = "tomato", lty = 2)
legend("bottomright", legend = c("Répétitions de CV", "Erreur moyenne", paste("k choisi =", premier$cv$k)),
       col = c("grey75", "steelblue", "tomato"), lty = c(1, 1, 2), bty = "n")
mtext("On retient le minimum de la courbe moyenne. Cette courbe utilise uniquement l'apprentissage.",
      side = 1, line = 4, cex = 0.85)

dev.off()

# 6. Comparer les performances sur les B découpages
ouvrir_png("03_boxplots_erreur_TVP_AUC.png", 1800, 750)
par(mfrow = c(1, 3), oma = c(2, 0, 3, 0), mar = c(5, 4, 3, 1))
boxplot(test_error, col = couleurs_methodes, ylab = "Taux d'erreur test",
        main = "Erreur : plus faible = mieux")
points(1:3, colMeans(test_error), pch = 18, col = "red")
boxplot(TVP, col = couleurs_methodes, ylab = "Sensibilité : M bien prédits",
        main = "Sensibilité : plus élevée = mieux")
points(1:3, colMeans(TVP), pch = 18, col = "red")
boxplot(AUC, col = couleurs_methodes, ylab = "AUC test",
        main = "AUC : plus élevée = mieux")
points(1:3, colMeans(AUC), pch = 18, col = "red")
mtext(paste("Comparaison sur les", B, "mêmes découpages apprentissage/test"),
      outer = TRUE, side = 3, line = 1, font = 2)
mtext("Les losanges rouges indiquent les moyennes. Le choix de k n'utilise aucun des tests.",
      outer = TRUE, side = 1, line = 0.5, cex = 0.8)

dev.off()

# 7. Le nombre de voisins retenu change-t-il selon l'apprentissage ?
ouvrir_png("04_frequence_k_choisi.png")
par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), mar = c(5, 5, 4, 2))
frequences_k <- table(choix_k$k)
maximum_k <- max(frequences_k)
positions_k <- barplot(frequences_k, col = "steelblue", xlab = "Nombre de voisins k retenu",
        ylab = "Nombre de découpages", main = paste("Choix de k sur les", B, "apprentissages"),
        ylim = c(0, maximum_k + 2), yaxt = "n")
axis(2, at = sort(unique(c(0, seq(0, maximum_k, by = 5), maximum_k))), las = 1)
text(positions_k, frequences_k, labels = as.integer(frequences_k), pos = 3)
mtext("Des k différents peuvent avoir des erreurs de CV proches ; le choix dépend aussi de l'échantillon.",
      side = 1, line = 4, cex = 0.85)

dev.off()

# 8. Matrices de confusion sur le même premier échantillon test
ouvrir_png("05_matrices_confusion.png", 1800, 750)
par(mfrow = c(1, 3), oma = c(2, 0, 3, 0), mar = c(2, 2, 3, 1))
for (methode in methodes) {
  confusion <- matrice_confusion(premier$ytrue, premier$predictions[[methode]])
  plot.new()
  voisins <- premier$modeles[[methode]]$k
  title(main = paste(methode, ":", voisins, if (voisins == 1) "voisin" else "voisins"), cex.main = 1)
  text(0.02, 0.9, paste(capture.output(print(confusion)), collapse = "\n"),
       adj = c(0, 1), family = "mono", cex = 1.35)
  texte <- c("Lignes : vrais diagnostics.", "Colonnes : prédictions.", "",
    paste("VP =", confusion["M", "M"], ": M bien prédits"),
    paste("FN =", confusion["M", "B"], ": M prédits B"),
    paste("FP =", confusion["B", "M"], ": B prédits M"),
    paste("VN =", confusion["B", "B"], ": B bien prédits"))
  text(0.02, 0.48, paste(texte, collapse = "\n"), adj = c(0, 1), cex = 0.85)
}
mtext("Matrices de confusion du découpage 1 : illustration sur un même test", outer = TRUE,
      side = 3, line = 1, font = 2)

dev.off()

# 9. Courbes ROC : comparer les scores P(M) sur le premier test
ouvrir_png("06_courbes_ROC.png", 1000, 900)
par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), mar = c(5, 5, 4, 2))
auc_premier <- numeric(length(methodes))
for (i in seq_along(methodes)) {
  pred_rocr <- prediction(premier$scores[[methodes[i]]], premier$ytrue,
                          label.ordering = c("B", "M"))
  crit <- performance(pred_rocr, "tpr", "fpr")
  auc_premier[i] <- performance(pred_rocr, "auc")@y.values[[1]]
  plot(crit, add = i > 1, col = couleurs_methodes[i], lwd = 2,
       main = "Courbes ROC du découpage 1", xlab = "Taux de faux positifs",
       ylab = "Sensibilité (taux de vrais positifs)")
}
abline(0, 1, lty = 2, col = "grey60")
legend("bottomright", legend = sprintf("%s : AUC = %.3f", methodes, auc_premier),
       col = couleurs_methodes, lty = 1, lwd = 2, bty = "n")
dev.off()

# 10. Visualiser les prédictions sur un plan d'ACP
# L'ACP est calculée sur le train et le test est projeté ensuite.
# C'est une visualisation ; le KNN utilise toujours les 30 variables.
acp_train <- prcomp(premier$Xtrain, center = TRUE, scale. = TRUE)
coord_test <- predict(acp_train, newdata = premier$Xtest)[, 1:2]
pct_axes <- 100 * acp_train$sdev^2 / sum(acp_train$sdev^2)
couleurs_diagnostic <- c(B = "steelblue", M = "tomato")
pred_cv <- premier$predictions[["KNN-CV"]]
erreurs <- pred_cv != premier$ytrue
ouvrir_png("07_predictions_plan_acp.png", 1600, 800)
par(mfrow = c(1, 2), oma = c(2, 0, 3, 0), mar = c(4, 4, 3, 1))
for (vue in 1:2) {
  classes <- if (vue == 1) premier$ytrue else pred_cv
  plot(coord_test, col = couleurs_diagnostic[as.character(classes)], pch = 19, cex = 0.7,
       xlab = sprintf("Axe 1 (%.1f %%)", pct_axes[1]), ylab = sprintf("Axe 2 (%.1f %%)", pct_axes[2]),
       main = if (vue == 1) "Vrais diagnostics du test" else "Prédictions de KNN-CV", asp = 1)
  if (vue == 2 && any(erreurs)) points(coord_test[erreurs, , drop = FALSE], pch = 1, cex = 1.4, lwd = 2)
  legend("topleft", c("B : bénin", "M : malin"), col = couleurs_diagnostic,
         pch = 19, bty = "n", cex = 0.8)
}
mtext("Découpage 1 : les cercles noirs signalent les erreurs", outer = TRUE, side = 3, line = 1, font = 2)
mtext("La projection en deux dimensions ne représente pas la frontière de décision dans les 30 variables.",
      outer = TRUE, side = 1, line = 0.5, cex = 0.8)

dev.off()

# 11. Bilan chiffré et interprétation
ouvrir_png("08_bilan.png", 1400, 900)
par(mfrow = c(1, 1), oma = c(0, 0, 0, 0), mar = c(2, 2, 4, 1))
plot.new()
title(main = paste("Bilan du KNN sur", B, "découpages"))
tableau <- resume_knn[, c("methode", "erreur", "erreur_sd", "TVP", "TFP", "precision", "F_mesure", "AUC")]
tableau[, 2:7] <- round(100 * tableau[, 2:7], 2)
tableau$AUC <- round(tableau$AUC, 3)
names(tableau) <- c("Methode", "Erreur_%", "SD_%", "TVP_%", "TFP_%", "Precision_%", "F_mesure_%", "AUC")
text(0.02, 0.93, paste(capture.output(print(tableau, row.names = FALSE)), collapse = "\n"),
     adj = c(0, 1), family = "mono", cex = 1)
cv_resume <- resume_knn[resume_knn$methode == "KNN-CV", ]
fixe_resume <- resume_knn[resume_knn$methode == "KNN-11", ]
prob_exemple <- premier$scores[["KNN-CV"]][1]
texte <- c(
  "TVP : proportion de M bien prédits. TFP : proportion de B prédits M.",
  "SD : écart-type des erreurs sur les découpages, et non intervalle de confiance.",
  "",
  sprintf("KNN-CV : erreur test moyenne = %.2f %% ; sensibilité moyenne = %.2f %% ; AUC moyenne = %.3f.",
          100 * cv_resume$erreur, 100 * cv_resume$TVP, cv_resume$AUC),
  sprintf("k retenu : médiane %.0f, minimum %d, maximum %d.", median(choix_k$k), min(choix_k$k), max(choix_k$k)),
  sprintf("Écart d'erreur moyenne (KNN-CV moins KNN-11) : %+.2f point de pourcentage.",
          100 * (cv_resume$erreur - fixe_resume$erreur)),
  paste("AUC moyenne la plus élevée parmi ces méthodes :", resume_knn$methode[which.max(resume_knn$AUC)], "."),
  "Les boxplots montrent la variation des performances selon les observations disponibles.",
  "La CV choisit k pour minimiser l'erreur sur l'apprentissage ; elle ne garantit pas la meilleure erreur sur chaque test.",
  "",
  sprintf("Exemple : première observation du test 1, ligne %d de la base.", premier$te[1]),
  sprintf("Score P(M) = %.3f ; prédiction = %s ; diagnostic connu après prédiction = %s.",
          prob_exemple, premier$predictions[["KNN-CV"]][1], premier$ytrue[1])
)
text(0.02, 0.63, paste(texte, collapse = "\n"), adj = c(0, 1), cex = 0.9)
dev.off()
cat("\nGraphiques enregistrés dans", dossier_fig, ":\n")
print(list.files(dossier_fig))
cat("Résultats sauvegardés : resultats/res_knn.rda\n")