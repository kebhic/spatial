# ECO6, chapitre 2 : la matrice V, ses lignes, ses colonnes, et les memes nombres sans inverser. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO6/code/02.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character")); n <- 48
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; s <- rowSums(C); W <- C / s; l <- mat2listw(W, style = "W")
i <- lire("pme/industrie_2014.csv"); d <- data.frame(y = log(1000 * i$emploi[match(w$code, i$code)] / w$population), urb = w$urbanisation / 10, ana = w$analphabetisme / 10)
r <- unname(lagsarlm(y ~ urb + ana, d, l, method = "eigen")$rho); V <- invIrM(l$neighbours, r, glist = l$weights, style = "W")
cat(sprintf("rho %.3f ; lignes de V : somme %.2f partout ; diagonale moyenne %.3f, de %.3f a %.3f\n", r, mean(rowSums(V)), mean(diag(V)), min(diag(V)), max(diag(V))))
k <- colSums(V); o <- order(-k); cat("Sommes des colonnes, en tete :", paste(w$wilaya[o[1:5]], sprintf("%.2f", k[o[1:5]])), "; en queue :", paste(w$wilaya[o[47:48]], sprintf("%.2f", k[o[47:48]])), "\n")
a <- match("Illizi", w$wilaya); b <- match("Ouargla", w$wilaya); cat(sprintf("V(Illizi, Ouargla) %.3f, V(Ouargla, Illizi) %.3f, rapport %.2f\n", V[a, b], V[b, a], V[a, b] / V[b, a]))
P <- as.matrix(as(powerWeights(as(l, "CsparseMatrix"), r, order = 8, X = diag(n)), "matrix")); e <- rep(0, n); e[match("Djelfa", w$wilaya)] <- 1; z <- solve(diag(n) - r * W, e)
cat(sprintf("Huit tours avec powerWeights : plus grand ecart avec V %.4f\nLa colonne de Djelfa sans inverser : ecart %.1e ; somme %.2f\n", max(abs(P - V)), max(abs(z - V[, which(e == 1)])), sum(z)))
