###########################################################################
# comparaison_knn_logistique.R – Projet ANADO : Breast Cancer Wisconsin
# Comparer le KNN et la régression logistique sur les MÊMES 50 découpages
#
# Pré-requis (à lancer avant, depuis la racine du projet) :
#   knn.R            -> resultats/res_knn.rda          (objet res_knn)
#   03_logistique.R  -> resultats/res_logistique.rda   (objet res_logistique)
# Sorties :
#   figures/comparaison/*.png
#   resultats/comparaison_knn_logistique.csv
###########################################################################

library(ROCR)
library(caret)   # knn3, pour la courbe ROC du découpage 1
if (file.exists("R/utils.R")) source("R/utils.R") else source("utils.R")
load("data/data_clean.rda")   # df, X, y
load("data/splits.rda")       # splits, SEED, B

dossier_fig <- "figures/comparaison"
dir.create(dossier_fig, recursive = TRUE, showWarnings = FALSE)
dir.create("resultats", showWarnings = FALSE)
ouvrir_png <- function(nom, largeur = 1200, hauteur = 800) {
  png(file.path(dossier_fig, nom), width = largeur, height = hauteur, res = 110)
}

###########################################################################
# 1. Rassembler les résultats des deux scripts
###########################################################################
load("resultats/res_knn.rda")          # res_knn (+ choix_k, premier, ...)
load("resultats/res_logistique.rda")   # res_logistique

# Méthodes comparées (noms tels qu'enregistrés par les deux scripts)
LOGIT_REF <- "Logistique ACP 5 comp."   # meilleure logistique
KNN_REF   <- "KNN-CV"                   # KNN avec k choisi par validation croisée
methodes <- c("KNN-1", "KNN-11", "KNN-CV", "Logistique 30 var.", "Logistique ACP 5 comp.")

res <- rbind(res_knn, res_logistique)
res <- res[res$methode %in% methodes, ]
res$methode <- factor(res$methode, levels = methodes)   # ordre d'affichage

# Vérification : les deux scripts doivent avoir utilisé les mêmes découpages
stopifnot(all(table(res$methode) == length(splits)))

###########################################################################
# 2. Tableau récapitulatif (moyenne et écart-type sur les 50 découpages)
###########################################################################
resume <- resumer_resultats(res)
tableau <- data.frame(
  methode      = resume$methode,
  erreur_pct   = round(100 * resume$erreur, 2),
  erreur_sd    = round(100 * resume$erreur_sd, 2),
  TVP_pct      = round(100 * resume$TVP, 1),
  TFP_pct      = round(100 * resume$TFP, 1),
  precision    = round(100 * resume$precision, 1),
  F_mesure     = round(100 * resume$F_mesure, 1),
  AUC          = round(resume$AUC, 3)
)
cat("\n===== Comparaison sur", length(splits), "découpages (moyennes, triées par erreur) =====\n")
print(tableau, row.names = FALSE)
write.csv(tableau, "resultats/comparaison_knn_logistique.csv", row.names = FALSE)

###########################################################################
# 3. Boxplots de l'erreur, de la sensibilité et de l'AUC
###########################################################################
couleurs <- c("grey80", "grey60", "steelblue", "rosybrown2", "tomato")
ouvrir_png("01_boxplots_erreur_TVP_AUC.png", 1900, 750)
par(mfrow = c(1, 3), oma = c(2, 0, 3, 0), mar = c(9, 4, 3, 1))
for (critere in c("erreur", "TVP", "AUC")) {
  titre <- switch(critere, erreur = "Erreur test (plus bas = mieux)",
                  TVP = "Sensibilité TVP (plus haut = mieux)", AUC = "AUC (plus haut = mieux)")
  boxplot(res[[critere]] ~ res$methode, col = couleurs, xlab = "", ylab = critere,
          main = titre, las = 2, cex.axis = 0.85)
  points(seq_along(methodes), tapply(res[[critere]], res$methode, mean), pch = 18, col = "red", cex = 1.4)
}
mtext(sprintf("KNN et régression logistique sur les %d mêmes découpages apprentissage/test", length(splits)),
      outer = TRUE, side = 3, line = 1, font = 2)
mtext("Losanges rouges : moyennes.", outer = TRUE, side = 1, line = 0.5, cex = 0.8)
dev.off()

###########################################################################
# 4. Comparaison appariée : même découpage, deux méthodes
###########################################################################
# Comme les deux méthodes sont évaluées sur les mêmes tests, on compare
# découpage par découpage : différence = erreur KNN-CV - erreur logistique.
e_knn   <- res$erreur[res$methode == KNN_REF][order(res$b[res$methode == KNN_REF])]
e_logit <- res$erreur[res$methode == LOGIT_REF][order(res$b[res$methode == LOGIT_REF])]
t_knn   <- res$TVP[res$methode == KNN_REF][order(res$b[res$methode == KNN_REF])]
t_logit <- res$TVP[res$methode == LOGIT_REF][order(res$b[res$methode == LOGIT_REF])]
diff_err <- e_knn - e_logit       # > 0 : la logistique fait moins d'erreurs
diff_tvp <- t_logit - t_knn       # > 0 : la logistique détecte plus de cancers

cat("\n===== Comparaison appariée :", KNN_REF, "contre", LOGIT_REF, "=====\n")
cat(sprintf("Erreur : logistique meilleure sur %d découpages, égalité sur %d, KNN meilleur sur %d\n",
            sum(diff_err > 0), sum(diff_err == 0), sum(diff_err < 0)))
cat(sprintf("Différence d'erreur moyenne (KNN - logistique) : %+.2f points\n", 100 * mean(diff_err)))
cat(sprintf("TVP : logistique meilleure sur %d découpages, égalité sur %d, KNN meilleur sur %d\n",
            sum(diff_tvp > 0), sum(diff_tvp == 0), sum(diff_tvp < 0)))
cat(sprintf("Différence de TVP moyenne (logistique - KNN) : %+.2f points\n", 100 * mean(diff_tvp)))

ouvrir_png("02_differences_appariees.png", 1400, 650)
par(mfrow = c(1, 2), oma = c(2, 0, 3, 0), mar = c(4, 5, 3, 1))
boxplot(100 * diff_err, col = "grey85", ylab = "Erreur KNN-CV - erreur logistique (points)",
        main = "Erreur : > 0 = la logistique fait mieux")
abline(h = 0, lty = 2, col = "red")
stripchart(100 * diff_err, vertical = TRUE, method = "jitter", pch = 19, cex = 0.6, add = TRUE)
boxplot(100 * diff_tvp, col = "grey85", ylab = "TVP logistique - TVP KNN-CV (points)",
        main = "Sensibilité : > 0 = la logistique détecte plus")
abline(h = 0, lty = 2, col = "red")
stripchart(100 * diff_tvp, vertical = TRUE, method = "jitter", pch = 19, cex = 0.6, add = TRUE)
mtext(sprintf("%s contre %s, découpage par découpage (%d découpages)", KNN_REF, LOGIT_REF, length(splits)),
      outer = TRUE, side = 3, line = 1, font = 2)
mtext("Chaque point est un découpage. Un écart d'une tumeur = 0,6 point d'erreur ou 1,6 point de TVP.",
      outer = TRUE, side = 1, line = 0.5, cex = 0.8)
dev.off()

###########################################################################
# 5. Courbes ROC sur le découpage 1
###########################################################################
dec  <- get_decoupage(df, splits, 1)
vars <- setdiff(names(df), "diagnosis")
ytest <- dec$test$diagnosis

# Logistique ACP 5 composantes (ACP calculée sur le train, comme dans 03_logistique.R)
pc  <- prcomp(dec$train[, vars], center = TRUE, scale. = TRUE)
ctr <- data.frame(diagnosis = dec$train$diagnosis, pc$x[, 1:5])
cte <- as.data.frame(predict(pc, newdata = dec$test[, vars])[, 1:5])
g   <- suppressWarnings(glm(diagnosis ~ ., data = ctr, family = binomial))
score_logit <- predict(g, newdata = cte, type = "response")

# KNN-CV : k retenu sur le découpage 1 dans knn.R, standardisation train -> test
k1 <- choix_k$k[choix_k$decoupage == 1]
z  <- standardiser_train_test(dec$train[, vars], dec$test[, vars])
gk <- knn3(x = as.matrix(z$train), y = dec$train$diagnosis, k = k1)
score_knn <- predict(gk, newdata = as.matrix(z$test), type = "prob")[, "M"]

roc_courbe <- function(score) {
  p <- prediction(score, ytest, label.ordering = c("B", "M"))
  list(roc = performance(p, "tpr", "fpr"), auc = performance(p, "auc")@y.values[[1]])
}
r_logit <- roc_courbe(score_logit)
r_knn   <- roc_courbe(score_knn)

ouvrir_png("03_ROC_decoupage1.png", 900, 850)
plot(r_logit$roc, col = "tomato", lwd = 2, main = "Courbes ROC – découpage 1 (test : 170 tumeurs)",
     xlab = "Taux de faux positifs (TFP)", ylab = "Taux de vrais positifs (TVP)")
plot(r_knn$roc, col = "steelblue", lwd = 2, add = TRUE)
abline(0, 1, lty = 2, col = "grey60")
legend("bottomright", bty = "n", lwd = 2, col = c("tomato", "steelblue"),
       legend = c(sprintf("%s : AUC = %.3f", LOGIT_REF, r_logit$auc),
                  sprintf("KNN-CV (k = %d) : AUC = %.3f", k1, r_knn$auc)))
dev.off()

cat("\nFigures enregistrées dans", dossier_fig, ":\n")
print(list.files(dossier_fig))
cat("Tableau : resultats/comparaison_knn_logistique.csv\n")