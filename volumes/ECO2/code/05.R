# ECO2, chapitre 5 : reseaux, routes et flux. R de base. L'algorithme de Floyd remplace celui de Dijkstra : le resultat est le meme.
# Depuis la racine du dépôt :  Rscript volumes/ECO2/code/05.R
floyd <- function(L) { diag(L) <- 0; for (k in seq_len(nrow(L))) L <- pmin(L, outer(L[, k], L[k, ], "+")); L }
inverse <- function(D, a = 1) { B <- D^-a; diag(B) <- 0; B / rowSums(B) }
plus_proches <- function(D, k) { diag(D) <- Inf; K <- D * 0; K[is.nan(K)] <- 0; for (i in seq_len(nrow(D))) K[i, order(D[i, ])[1:k]] <- 1; K }
moran <- function(W, y) { z <- y - mean(y); length(y) / sum(W) * sum(z * (W %*% z)) / sum(z^2) }

cat("1. Quatre villes (exemple invente)\n")
v <- c("A", "B", "C", "D"); L <- matrix(Inf, 4, 4, dimnames = list(v, v))
pose <- function(L, a, b, km) { L[a, b] <- L[b, a] <- km; L }
L <- pose(pose(pose(pose(L, "A", "B", 10), "B", "C", 15), "C", "D", 5), "A", "C", 40)
print(floyd(L)); print(round(inverse(floyd(L)), 3))
cat("avec le tunnel, ligne de A :", floyd(pose(L, "A", "C", 12))["A", ], " poids", round(inverse(floyd(pose(L, "A", "C", 12)))["A", ], 3), "\n")

cat("\n2. Camions entre trois villes (exemple invente)\n")
F3 <- matrix(c(0, 30, 10, 20, 0, 20, 5, 15, 0), 3, byrow = TRUE); y3 <- c(10, 20, 40)
cat("clients :", (F3 / rowSums(F3)) %*% y3, "\n")
G3 <- t(F3); cat("fournisseurs :", (G3 / rowSums(G3)) %*% y3, "\n")

cat("\n3. Les 48 chefs-lieux\n")
p <- read.csv("donnees/algerie/points_48.csv", colClasses = c(code = "character")); y <- read.csv("donnees/algerie/wilayas_2008.csv")$analphabetisme
r <- read.csv("donnees/algerie/routes_48.csv", colClasses = c(code_i = "character", code_j = "character"))
carre <- function(x) { M <- matrix(0, 48, 48); ij <- cbind(match(r$code_i, p$code), match(r$code_j, p$code)); M[ij] <- x; M[ij[, 2:1]] <- x; M }
vol <- carre(r$km_vol); route <- carre(r$km_route)
cat("detour median :", round(median(r$km_route / r$km_vol), 2), "\n")
cat("choix communs, k = 4 :", sum(plus_proches(vol, 4) * plus_proches(route, 4)), "\n")
cat("Moran, 4 plus proches :", round(c(moran(plus_proches(vol, 4) / 4, y), moran(plus_proches(route, 4) / 4, y)), 3), "\n")
for (a in 1:2) cat("Moran, distance inverse, puissance", a, ":", round(c(moran(inverse(vol, a), y), moran(inverse(route, a), y)), 3), "\n")

cat("\n4. Le commerce entre huit pays, 2006, en %\n")
f <- read.csv("donnees/commerce/flux_2006.csv"); pays <- unique(f$origine)
FL <- matrix(0, 8, 8, dimnames = list(pays, pays)); FL[cbind(f$origine, f$destination)] <- f$flux
cat("clients\n"); print(round(100 * FL / rowSums(FL), 1)); G <- t(FL); cat("fournisseurs\n"); print(round(100 * G / rowSums(G), 1))
