###########################################################################
# utils.R – Fonctions communes du projet ANADO (Breast Cancer)
###########################################################################

# -------------------------------------------------------------------------
# Standardisation apprentissage -> test (pour le KNN)
# -------------------------------------------------------------------------
# On calcule la moyenne et l'écart-type sur l'échantillon d'APPRENTISSAGE
# uniquement, puis on applique ces mêmes valeurs à l'échantillon TEST.
# (cf. remarque finale de comparaisons.R : sinon le test "fuit" dans l'apprentissage)
#
# Entrées : Xtrain, Xtest = data.frames (ou matrices) de variables quantitatives
# Sortie  : liste avec train, test (data.frames standardisés), moyennes, ecarts_types
standardiser_train_test <- function(Xtrain, Xtest) {
  Xtrain <- as.data.frame(Xtrain)
  Xtest  <- as.data.frame(Xtest)
  moyennes     <- colMeans(Xtrain)
  ecarts_types <- apply(Xtrain, 2, sd)
  ecarts_types[ecarts_types == 0] <- 1   # sécurité : variable constante dans le train
  train <- as.data.frame(scale(Xtrain, center = moyennes, scale = ecarts_types))
  test  <- as.data.frame(scale(Xtest,  center = moyennes, scale = ecarts_types))
  list(train = train, test = test, moyennes = moyennes, ecarts_types = ecarts_types)
}

# -------------------------------------------------------------------------
# Récupérer le découpage numéro b
# -------------------------------------------------------------------------
# splits : liste créée par 00_pretraitement.R (un vecteur d'indices train par découpage)
# Exemple :
#   load("data/data_clean.rda"); load("data/splits.rda")
#   dec <- get_decoupage(df, splits, b = 1)
#   g <- glm(diagnosis ~ ., data = dec$train, family = binomial)
get_decoupage <- function(df, splits, b) {
  tr <- splits[[b]]
  list(train = df[tr, ], test = df[-tr, ], tr = tr)
}

###########################################################################
# Évaluation commune des méthodes de classification
###########################################################################
# Convention du projet : M = classe positive (1), B = classe négative (0).
#
#                       classes prédites
#                       M (positif)  B (négatif)
#   vraies   M          VP           FN
#   classes  B          FP           VN
#
# Entrées :
#   ytrue : vraies classes de l'échantillon test (facteur ou texte "B"/"M")
#   ypred : classes prédites (facteur ou texte). Si NULL, elles sont calculées
#           à partir du score et du seuil.
#   score : probabilité a posteriori d'être M, P(Y = M | X = x). Nécessaire pour l'AUC.
#   seuil : seuil de décision s (0.5 par défaut = règle du maximum a posteriori)
#
# Sortie : vecteur nommé (erreur, TVP, TFP, specificite, precision, F_mesure, AUC)
#
# Comment obtenir le score selon la méthode (colonne "M" des probabilités) :
#   KNN (caret::knn3)      : predict(g, newdata, type = "prob")[, "M"]
#   Logistique (glm)       : predict(g, newdata, type = "response")
#   LDA / QDA (MASS)       : predict(g, newdata)$posterior[, "M"]
#   Bayésien naïf (klaR)   : predict(g, newdata)$posterior[, "M"]
#   CART (rpart)           : predict(g, newdata, type = "prob")[, "M"]
#   Forêt (randomForest)   : predict(g, newdata, type = "prob")[, "M"]
evaluer <- function(ytrue, ypred = NULL, score = NULL, seuil = 0.5) {
  ytrue <- factor(as.character(ytrue), levels = c("B", "M"))
  if (is.null(ypred)) {
    if (is.null(score)) stop("Donner ypred ou score")
    ypred <- ifelse(score >= seuil, "M", "B")
  }
  ypred <- factor(as.character(ypred), levels = c("B", "M"))

  VP <- sum(ytrue == "M" & ypred == "M")
  FN <- sum(ytrue == "M" & ypred == "B")
  FP <- sum(ytrue == "B" & ypred == "M")
  VN <- sum(ytrue == "B" & ypred == "B")

  TVP       <- VP / (VP + FN)                       # sensibilité, rappel
  TFP       <- FP / (FP + VN)                       # 1 - spécificité
  precision <- if (VP + FP > 0) VP / (VP + FP) else NA
  F_mesure  <- if (!is.na(precision) && TVP + precision > 0)
                 2 * TVP * precision / (TVP + precision) else NA

  AUC <- NA
  if (!is.null(score) && nlevels(droplevels(ytrue)) == 2) {
    pred_rocr <- ROCR::prediction(score, ytrue, label.ordering = c("B", "M"))
    AUC <- ROCR::performance(pred_rocr, "auc")@y.values[[1]]
  }

  c(erreur      = mean(ytrue != ypred),
    TVP         = TVP,
    TFP         = TFP,
    specificite = 1 - TFP,
    precision   = precision,
    F_mesure    = F_mesure,
    AUC         = AUC)
}

# Matrice de confusion avec les conventions du projet (M en premier)
matrice_confusion <- function(ytrue, ypred) {
  table(vraie  = factor(as.character(ytrue), levels = c("M", "B")),
        predite = factor(as.character(ypred), levels = c("M", "B")))
}

###########################################################################
# Comparaison des méthodes sur les B découpages
###########################################################################
# Format commun des résultats : un data.frame avec une ligne par (méthode, découpage)
#   colonnes : methode, b, erreur, TVP, TFP, specificite, precision, F_mesure, AUC
#
# Exemple d'utilisation (régression logistique) :
#   res <- NULL
#   for (b in seq_along(splits)) {
#     dec   <- get_decoupage(df, splits, b)
#     g     <- glm(diagnosis ~ ., data = dec$train, family = binomial)
#     score <- predict(g, newdata = dec$test, type = "response")
#     res   <- ajouter_resultat(res, "Logistique", b, evaluer(dec$test$diagnosis, score = score))
#   }
#   resumer_resultats(res)
#   boxplot_comparaison(res, "erreur")
ajouter_resultat <- function(res, methode, b, criteres) {
  ligne <- data.frame(methode = methode, b = b, t(criteres))
  if (is.null(res)) ligne else rbind(res, ligne)
}

# Moyenne et écart-type de chaque critère, par méthode
resumer_resultats <- function(res) {
  criteres <- setdiff(names(res), c("methode", "b"))
  moy <- aggregate(res[criteres], by = list(methode = res$methode), FUN = mean, na.rm = TRUE)
  et  <- aggregate(res[criteres], by = list(methode = res$methode), FUN = sd,   na.rm = TRUE)
  names(et)[-1] <- paste0(names(et)[-1], "_sd")
  out <- merge(moy, et, by = "methode")
  out[order(out$erreur), ]
}

# Boxplot d'un critère pour toutes les méthodes (comme dans comparaisons.R)
boxplot_comparaison <- function(res, critere = "erreur", fichier = NULL) {
  if (!is.null(fichier)) png(fichier, width = 1000, height = 600)
  boxplot(res[[critere]] ~ res$methode, col = "tomato", xlab = "", ylab = critere,
          main = sprintf("%s sur %d découpages apprentissage/test", critere,
                         length(unique(res$b))), cex.main = 1)
  if (!is.null(fichier)) dev.off()
}