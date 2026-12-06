###########################################################################
# 03_logistique.R – Projet ANADO : Breast Cancer Wisconsin
# Régression logistique :
#   A. Modèle sur toutes les données : interprétation des coefficients
#   B. Comparaison sur les 50 découpages : 30 variables vs composantes de l'ACP
#   C. Choix du seuil de décision (TVP, TFP, courbe ROC) comme dans le cours
#
# À lancer depuis la racine du projet :  source("R/03_logistique.R")
# Pré-requis : R/00_pretraitement.R (data/data_clean.rda, data/splits.rda), R/utils.R
# Sorties :
#   resultats/res_logistique.rda      -> res_logistique (format commun pour la comparaison finale)
#   resultats/logistique_*.csv        -> coefficients, résumé des performances
#   figures/logistique_*.png          -> boxplots, courbes TVP/TFP, courbe ROC
###########################################################################

library(ROCR)
load("data/data_clean.rda")   # df, X, X_brut, Z, y
load("data/splits.rda")       # splits, SEED, B, PROP
source("utils.R")           # get_decoupage, evaluer, ajouter_resultat, ...
dir.create("figures",   showWarnings = FALSE)
dir.create("figures/logistique",   showWarnings = FALSE)

dir.create("resultats", showWarnings = FALSE)
set.seed(SEED)

K_GRILLE  <- c(2, 3, 5, 6)  # nombres de composantes de l'ACP testés
K_SEUIL   <- 5              # modèle ACP utilisé pour l'étude du seuil
TVP_CIBLE <- 0.95           # sensibilité visée lors du choix du seuil

###########################################################################
# Fonction : apprendre sur train, renvoyer le score P(Y = M | X) sur test
###########################################################################
# modele = "complet" : logistique sur les 30 variables
# modele = "acp"     : logistique sur les k premières composantes d'une ACP normée
#                      calculée sur le TRAIN uniquement (le test est projeté ensuite)
score_logistique <- function(train, test, modele = "complet", k = 5) {
  vars <- setdiff(names(train), "diagnosis")
  if (modele == "complet") {
    g <- suppressWarnings(glm(diagnosis ~ ., data = train, family = binomial))
    return(suppressWarnings(predict(g, newdata = test, type = "response")))
  }
  pc  <- prcomp(train[, vars], center = TRUE, scale. = TRUE)
  ctr <- data.frame(diagnosis = train$diagnosis, pc$x[, 1:k, drop = FALSE])
  cte <- as.data.frame(predict(pc, newdata = test[, vars])[, 1:k, drop = FALSE])
  g <- suppressWarnings(glm(diagnosis ~ ., data = ctr, family = binomial))
  predict(g, newdata = cte, type = "response")
}

###########################################################################
# A. Interprétation : modèles ajustés sur toutes les données
###########################################################################
cat("================ A. Interprétation des coefficients ================\n")

# A.1 Sur les 30 variables standardisées (coefficients comparables entre variables)
don_std <- data.frame(diagnosis = y, Z)
avertissements <- character(0)
g_complet <- withCallingHandlers(
  glm(diagnosis ~ ., data = don_std, family = binomial),
  warning = function(w) {
    avertissements <<- c(avertissements, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
cat("Avertissements de glm sur les 30 variables :\n")
print(unique(avertissements))
# -> "fitted probabilities numerically 0 or 1" : séparation (quasi) complète des classes ;
#    combinée à la colinéarité (radius/perimeter/area...), elle rend les coefficients
#    énormes et instables : ils ne sont PAS interprétables.
coef_complet <- summary(g_complet)$coefficients
write.csv(round(coef_complet, 4), "resultats/logistique_coefficients_30var.csv")
cat("\nCoefficients (30 variables standardisées) – valeurs absolues extrêmes :\n")
print(round(range(abs(coef_complet[-1, "Estimate"])), 1))

# A.2 Sur les K_SEUIL premières composantes de l'ACP (non corrélées)
pc_tout  <- prcomp(X, center = TRUE, scale. = TRUE)
don_pc   <- data.frame(diagnosis = y, pc_tout$x[, 1:K_SEUIL])
g_pc     <- glm(diagnosis ~ ., data = don_pc, family = binomial)
coef_pc  <- summary(g_pc)$coefficients
odds_pc  <- cbind(coef_pc, odds_ratio = exp(coef_pc[, "Estimate"]))
write.csv(round(odds_pc, 4), "resultats/logistique_coefficients_acp.csv")
cat("\nLogistique sur les", K_SEUIL, "premières composantes de l'ACP :\n")
print(round(odds_pc, 3))
# Lecture : odds_ratio = facteur multiplicatif de la cote P(M)/P(B) quand la composante
# augmente d'une unité. Attention : le signe d'une composante de prcomp est arbitraire
# (comparer avec le sens des axes de FactoMineR avant d'interpréter).

###########################################################################
# B. Comparaison sur les 50 découpages apprentissage/test
###########################################################################
cat("\n================ B. Performances sur", B, "découpages ================\n")
res_logistique <- NULL
seuils_choisis <- rep(NA, B)

for (b in seq_len(B)) {
  dec   <- get_decoupage(df, splits, b)
  ytest <- dec$test$diagnosis

  # Modèle sur les 30 variables (seuil 0.5)
  score <- score_logistique(dec$train, dec$test, "complet")
  res_logistique <- ajouter_resultat(res_logistique, "Logistique 30 var.", b,
                                     evaluer(ytest, score = score))

  # Modèles sur k composantes de l'ACP (seuil 0.5)
  for (k in K_GRILLE) {
    score <- score_logistique(dec$train, dec$test, "acp", k)
    res_logistique <- ajouter_resultat(res_logistique, sprintf("Logistique ACP %d comp.", k),
                                       b, evaluer(ytest, score = score))
  }
}

resume <- resumer_resultats(res_logistique)
write.csv(resume, "resultats/logistique_resume.csv", row.names = FALSE)
print(resume[, c("methode", "erreur", "erreur_sd", "TVP", "TFP", "AUC")], digits = 3)

boxplot_comparaison(res_logistique, "erreur", "figures/logistique/logistique_boxplot_erreur.png")
boxplot_comparaison(res_logistique, "TVP",    "figures/logistique/logistique_boxplot_TVP.png")

###########################################################################
# C. Choix du seuil de décision
###########################################################################
cat("\n================ C. Choix du seuil ================\n")

# C.1 Illustration sur le 1er découpage (comme les slides 23 à 27 du cours)
dec   <- get_decoupage(df, splits, 1)
score <- score_logistique(dec$train, dec$test, "acp", K_SEUIL)
pred_rocr <- prediction(score, dec$test$diagnosis, label.ordering = c("B", "M"))
crit <- performance(pred_rocr, "tpr", "fpr")
s    <- pred_rocr@cutoffs[[1]]
tvp  <- crit@y.values[[1]]
tfp  <- crit@x.values[[1]]

png("figures/logistique/logistique_TVP_TFP_seuil.png", width = 800, height = 550)
plot(s, tvp, type = "l", col = "red", ylim = c(0, 1), xlim = c(0, 1), xlab = "seuil s",
     ylab = "", main = sprintf("Logistique ACP %d comp. – découpage 1", K_SEUIL))
lines(s, tfp, col = "blue")
abline(v = 0.5, lty = 2)
legend("topright", lty = 1, col = c("red", "blue"), bty = "n",
       legend = c("Taux de vrais positifs (TVP)", "Taux de faux positifs (TFP)"))
dev.off()

auc1 <- performance(pred_rocr, "auc")@y.values[[1]]
png("figures/logistique/logistique_ROC.png", width = 650, height = 600)
plot(crit, col = "blue", lwd = 2,
     main = sprintf("Courbe ROC – logistique ACP %d comp. (AUC = %.3f)", K_SEUIL, auc1))
abline(a = 0, b = 1, col = "red", lty = 2)
dev.off()

cat("Matrice de confusion du découpage 1 avec s = 0.5 :\n")
print(matrice_confusion(dec$test$diagnosis, ifelse(score >= 0.5, "M", "B")))

# C.2 Choix du seuil SANS utiliser le test :
#     on prédit le train par validation croisée 5-folds, puis on prend le plus grand
#     seuil s qui donne TVP(s) >= TVP_CIBLE sur ces prédictions.
choisir_seuil <- function(train, modele, k, tvp_cible = TVP_CIBLE, nfolds = 5) {
  index <- sample(rep(1:nfolds, length.out = nrow(train)))
  score_cv <- numeric(nrow(train))
  for (j in 1:nfolds) {
    score_cv[index == j] <- score_logistique(train[index != j, ], train[index == j, ], modele, k)
  }
  est_M <- train$diagnosis == "M"
  for (s in sort(unique(score_cv), decreasing = TRUE)) {
    if (mean(score_cv[est_M] >= s) >= tvp_cible) return(s)
  }
  min(score_cv)
}

nom_seuil <- sprintf("Logistique ACP %d comp. (seuil TVP>=%.2f)", K_SEUIL, TVP_CIBLE)
for (b in seq_len(B)) {
  dec <- get_decoupage(df, splits, b)
  seuils_choisis[b] <- choisir_seuil(dec$train, "acp", K_SEUIL)
  score <- score_logistique(dec$train, dec$test, "acp", K_SEUIL)
  res_logistique <- ajouter_resultat(res_logistique, nom_seuil, b,
                                     evaluer(dec$test$diagnosis, score = score,
                                             seuil = seuils_choisis[b]))
}
cat("Seuils choisis sur les", B, "découpages :\n")
print(summary(seuils_choisis))

# Comparaison seuil 0.5 / seuil adapté
compar <- resumer_resultats(res_logistique[res_logistique$methode %in%
            c(sprintf("Logistique ACP %d comp.", K_SEUIL), nom_seuil), ])
print(compar[, c("methode", "erreur", "TVP", "TFP", "precision", "F_mesure")], digits = 3)
# -> le seuil adapté augmente la sensibilité (moins de cancers ratés)
#    au prix de plus de faux positifs (et souvent d'un taux d'erreur un peu plus élevé).

###########################################################################
# Sauvegarde
###########################################################################
save(res_logistique, seuils_choisis, file = "resultats/res_logistique.rda")
write.csv(resumer_resultats(res_logistique), "resultats/logistique_resume.csv", row.names = FALSE)

cat("\n=================== Régression logistique terminée ===================\n")
cat("resultats/res_logistique.rda : res_logistique (à combiner avec les autres méthodes)\n")
cat("Figures : figures/logistique/logistique_*.png | Tableaux : resultats/logistique_*.csv\n")