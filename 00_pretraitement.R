###########################################################################
# 00_pretraitement.R – Projet ANADO : Breast Cancer Wisconsin
# Étape 1 : chargement, vérifications, description, standardisation,
#           découpages apprentissage/test
#
# À lancer depuis la racine du projet :  source("R/00_pretraitement.R")
# Sorties :
#   data/data_clean.rda  -> df (diagnosis + 30 variables), X, X_brut, Z, y
#   data/splits.rda      -> splits (50 découpages train stratifiés), SEED, B, PROP
#   figures/*.png        -> graphiques descriptifs
#   resultats/*.csv      -> tableaux descriptifs
###########################################################################

# ---------------------------- Paramètres ---------------------------------
FICHIER      <- "data/BreastCancer.rda"  # .csv ou .rda : adapter au fichier fourni
SEED         <- 2026             # graine commune à tout le projet
B            <- 50               # nombre de découpages apprentissage/test
PROP         <- 0.7              # proportion de l'échantillon d'apprentissage
TRANSFO_LOG  <- FALSE            # TRUE = log(1+x) sur les variables très asymétriques
SEUIL_ASYM   <- 1                # |asymétrie| au-delà de laquelle on transforme
SEUIL_COR    <- 0.9              # seuil pour lister les paires très corrélées

dir.create("data",      showWarnings = FALSE)
dir.create("figures",   showWarnings = FALSE)
dir.create("resultats", showWarnings = FALSE)

###########################################################################
# 1. Chargement
###########################################################################
ext <- tolower(tools::file_ext(FICHIER))
if (ext == "csv") {
  brut <- load(FICHIER)
} else if (ext %in% c("rda", "rdata")) {
  env <- new.env()
  load(FICHIER, envir = env)
  brut <- as.data.frame(get(ls(env)[1], envir = env))
} else {
  stop("Format de fichier non reconnu : utiliser un .csv ou un .rda")
}
cat("Données brutes :", nrow(brut), "lignes x", ncol(brut), "colonnes\n")
str(brut)

###########################################################################
# 2. Nettoyage des colonnes
###########################################################################
# Variable cible
col_cible <- grep("^diagnos", names(brut), ignore.case = TRUE, value = TRUE)[1]
if (is.na(col_cible)) stop("Colonne 'diagnosis' introuvable : vérifier le nom de la cible")

# Colonnes à retirer : identifiant, colonnes entièrement vides
# (le CSV Kaggle contient souvent une dernière colonne vide 'X')
col_id    <- grep("^(id|x)$", names(brut), ignore.case = TRUE, value = TRUE)
col_vides <- names(brut)[colSums(!is.na(brut)) == 0]
cat("Colonnes retirées :", paste(unique(c(col_id, col_vides)), collapse = ", "), "\n")

# Variables explicatives = colonnes numériques restantes
col_expl <- setdiff(names(brut), c(col_cible, col_id, col_vides))
col_expl <- col_expl[sapply(brut[col_expl], is.numeric)]
X_brut <- brut[, col_expl]
cat("Nombre de variables explicatives :", ncol(X_brut), "(30 attendues)\n")
if (ncol(X_brut) != 30) warning("Le nombre de variables n'est pas 30 : vérifier les colonnes")

###########################################################################
# 3. Recodage de la cible : M = classe positive
###########################################################################
# Accepte "M"/"B" ou "malignant"/"benign"
y_txt <- toupper(substr(trimws(as.character(brut[[col_cible]])), 1, 1))
if (!all(y_txt %in% c("M", "B"))) stop("Modalités de la cible non reconnues (M/B attendues)")
y <- factor(y_txt, levels = c("B", "M"))
# Niveaux dans l'ordre (B, M) : glm() modélise donc P(Y = M | X), M = positif.
# Pour ROCR : prediction(score, y, label.ordering = c("B", "M"))
print(table(y))
print(round(prop.table(table(y)), 3))

###########################################################################
# 4. Vérifications : valeurs manquantes, doublons
###########################################################################
na_par_var <- colSums(is.na(X_brut))
cat("Valeurs manquantes :", sum(na_par_var), "\n")
if (sum(na_par_var) > 0) {
  print(na_par_var[na_par_var > 0])
  garder <- complete.cases(X_brut)
  cat("->", sum(!garder), "individus avec valeurs manquantes retirés\n")
  X_brut <- X_brut[garder, ]
  y <- y[garder]
}

doublons <- duplicated(cbind(X_brut, y))
cat("Doublons :", sum(doublons), "\n")
if (sum(doublons) > 0) {
  X_brut <- X_brut[!doublons, ]
  y <- y[!doublons]
}
rownames(X_brut) <- NULL
n <- nrow(X_brut)
cat("Données finales :", n, "individus x", ncol(X_brut), "variables\n")

###########################################################################
# 5. Statistiques descriptives
###########################################################################
asymetrie <- function(x) mean((x - mean(x))^3) / sd(x)^3

desc <- data.frame(
  variable   = names(X_brut),
  moyenne    = sapply(X_brut, mean),
  ecart_type = sapply(X_brut, sd),
  min        = sapply(X_brut, min),
  mediane    = sapply(X_brut, median),
  max        = sapply(X_brut, max),
  asymetrie  = sapply(X_brut, asymetrie),
  moyenne_B  = sapply(X_brut, function(x) mean(x[y == "B"])),
  moyenne_M  = sapply(X_brut, function(x) mean(x[y == "M"]))
)
# Écart de moyennes M - B en nombre d'écarts-types : mesure simple du pouvoir séparateur
desc$ecart_M_B_std <- (desc$moyenne_M - desc$moyenne_B) / desc$ecart_type
desc <- desc[order(-abs(desc$ecart_M_B_std)), ]
rownames(desc) <- NULL
write.csv(desc, "resultats/statistiques_descriptives.csv", row.names = FALSE)
cat("\nVariables qui séparent le plus M et B (écart de moyennes standardisé) :\n")
print(head(desc[, c("variable", "moyenne_B", "moyenne_M", "ecart_M_B_std")], 10), digits = 3)

# Échelles très différentes -> justifie la standardisation
cat("\nÉcarts-types des variables (min / max) :",
    signif(min(desc$ecart_type), 3), "/", signif(max(desc$ecart_type), 3), "\n")

# Boxplots par diagnostic (3 figures de 10 variables)
blocs <- split(names(X_brut), ceiling(seq_along(X_brut) / 10))
for (k in seq_along(blocs)) {
  png(sprintf("figures/boxplots_diagnostic_%d.png", k), width = 1600, height = 700)
  par(mfrow = c(2, 5), mar = c(3, 3, 3, 1))
  for (v in blocs[[k]]) {
    boxplot(X_brut[[v]] ~ y, main = v, xlab = "", ylab = "",
            col = c("steelblue", "tomato"))
  }
  dev.off()
}

# Histogrammes (distributions et asymétries)
for (k in seq_along(blocs)) {
  png(sprintf("figures/histogrammes_%d.png", k), width = 1600, height = 700)
  par(mfrow = c(2, 5), mar = c(3, 3, 3, 1))
  for (v in blocs[[k]]) {
    hist(X_brut[[v]], main = sprintf("%s\nasym. = %.2f", v, asymetrie(X_brut[[v]])),
         xlab = "", ylab = "", col = "grey80", breaks = 30)
  }
  dev.off()
}

###########################################################################
# 6. Valeurs extrêmes (règle des boxplots : 1.5 x IQR)
###########################################################################
est_extreme <- function(x) {
  q <- quantile(x, c(0.25, 0.75))
  iqr <- q[2] - q[1]
  x < q[1] - 1.5 * iqr | x > q[2] + 1.5 * iqr
}
extremes <- sapply(X_brut, est_extreme)          # matrice n x p de TRUE/FALSE
nb_extremes_var <- colSums(extremes)
nb_extremes_ind <- rowSums(extremes)
cat("\nNombre de valeurs extrêmes par variable :\n")
print(sort(nb_extremes_var, decreasing = TRUE))
cat("\nIndividus extrêmes sur au moins 5 variables :", sum(nb_extremes_ind >= 5), "\n")
cat("Diagnostic de ces individus :\n")
print(table(y[nb_extremes_ind >= 5]))
# Décision : on GARDE les valeurs extrêmes. Ce sont des mesures réelles (pas des
# erreurs de saisie), souvent des tumeurs malignes de grande taille : les retirer
# ferait perdre justement les cas les plus informatifs.

###########################################################################
# 7. Transformation logarithmique (optionnelle)
###########################################################################
# Plusieurs variables (surtout les "se"/"error" et area) sont très asymétriques.
# Certaines valent 0 (concavity, concave points) -> on utilise log(1 + x).
var_asym <- desc$variable[abs(desc$asymetrie) > SEUIL_ASYM]
cat("\nVariables avec |asymétrie| >", SEUIL_ASYM, ":", length(var_asym), "\n")
print(var_asym)

X <- X_brut
if (TRANSFO_LOG) {
  for (v in var_asym) X[[v]] <- log1p(X[[v]])
  cat("Transformation log(1+x) appliquée à", length(var_asym), "variables\n")
} else {
  cat("Pas de transformation : on garde les variables brutes (interprétation plus simple)\n")
}

###########################################################################
# 8. Corrélations
###########################################################################
R <- cor(X)
png("figures/matrice_correlation.png", width = 1200, height = 1200)
if (requireNamespace("corrplot", quietly = TRUE)) {
  corrplot::corrplot(R, method = "color", type = "upper", tl.cex = 0.8, tl.col = "black",
                     order = "hclust")
} else {
  heatmap(R, symm = TRUE, margins = c(12, 12))
}
dev.off()

# Paires très corrélées (|r| > SEUIL_COR)
idx <- which(abs(R) > SEUIL_COR & upper.tri(R), arr.ind = TRUE)
paires <- data.frame(var1 = rownames(R)[idx[, 1]],
                     var2 = colnames(R)[idx[, 2]],
                     r    = round(R[idx], 3))
paires <- paires[order(-abs(paires$r)), ]
write.csv(paires, "resultats/paires_tres_correlees.csv", row.names = FALSE)
cat("\nPaires de variables avec |r| >", SEUIL_COR, ":", nrow(paires), "\n")
print(head(paires, 15), row.names = FALSE)
# -> forte redondance (radius / perimeter / area, mean / worst) :
#    justifie l'ACP et annonce la colinéarité pour la logistique et la LDA.

###########################################################################
# 9. Standardisation
###########################################################################
# Pour l'ACP : FactoMineR::PCA(X, scale.unit = TRUE) standardise lui-même -> utiliser X.
# Pour le clustering (k-means, CAH) : utiliser Z (données centrées-réduites).
# Pour le KNN : NE PAS utiliser Z, mais standardiser_train_test() de utils.R
#               (moyennes et écarts-types calculés sur le train uniquement).
Z <- scale(X)
cat("\nZ : moyennes ~ 0 :", all(abs(colMeans(Z)) < 1e-10),
    "| écarts-types = 1 :", all(abs(apply(Z, 2, sd) - 1) < 1e-10), "\n")

df <- data.frame(diagnosis = y, X)

###########################################################################
# 10. Découpages apprentissage/test (stratifiés, communs à tout le projet)
###########################################################################
# Stratification : chaque échantillon d'apprentissage garde ~37 % de tumeurs malignes.
set.seed(SEED)
idx_M <- which(y == "M")
idx_B <- which(y == "B")
splits <- lapply(seq_len(B), function(b) {
  sort(c(sample(idx_M, round(PROP * length(idx_M))),
         sample(idx_B, round(PROP * length(idx_B)))))
})

# Vérification
taille_train <- sapply(splits, length)
prop_M_train <- sapply(splits, function(tr) mean(y[tr] == "M"))
prop_M_test  <- sapply(splits, function(tr) mean(y[-tr] == "M"))
cat("\nDécoupages :", B, "| taille train =", unique(taille_train),
    "| taille test =", n - unique(taille_train), "\n")
cat("Proportion de M : train", round(mean(prop_M_train), 3),
    "/ test", round(mean(prop_M_test), 3), "/ total", round(mean(y == "M"), 3), "\n")

###########################################################################
# 11. Sauvegarde
###########################################################################
save(df, X, X_brut, Z, y, TRANSFO_LOG, file = "data/data_clean.rda")
save(splits, SEED, B, PROP, file = "data/splits.rda")

cat("\n====================== Prétraitement terminé ======================\n")
cat("data/data_clean.rda : df, X, X_brut, Z, y\n")
cat("data/splits.rda     : splits (", B, " découpages), SEED, B, PROP\n", sep = "")
cat("figures/            : boxplots, histogrammes, matrice de corrélation\n")
cat("resultats/          : statistiques descriptives, paires très corrélées\n")
cat("\nUtilisation dans les autres scripts :\n")
cat('  load("data/data_clean.rda"); load("data/splits.rda"); source("R/utils.R")\n')
cat('  dec <- get_decoupage(df, splits, b = 1)   # dec$train, dec$test\n')