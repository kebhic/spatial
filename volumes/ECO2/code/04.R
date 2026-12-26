# ECO2, chapitre 4 : les k plus proches voisins. R de base, puis contrôle avec spdep s'il est installé.
# Depuis la racine du dépôt :  Rscript volumes/ECO2/code/04.R
R <- 6371
grand_cercle <- function(lon, lat) {
  l <- lon * pi / 180; p <- lat * pi / 180
  h <- sin(outer(p, p, "-") / 2)^2 + outer(cos(p), cos(p)) * sin(outer(l, l, "-") / 2)^2
  2 * R * asin(sqrt(h))
}
plus_proches <- function(D, k) {          # ligne = celui qui choisit, colonne = celui qui est choisi
  diag(D) <- Inf; K <- D * 0; diag(K) <- 0
  for (i in seq_len(nrow(D))) K[i, order(D[i, ])[seq_len(k)]] <- 1
  K
}
moran <- function(W, y) { z <- y - mean(y); length(y) / sum(W) * sum(z * (W %*% z)) / sum(z^2) }

cat("1. Cinq communes sur une route (exemple invente), k = 2\n")
x <- c(A = 0, B = 2, C = 5, D = 9, E = 20); K5 <- plus_proches(as.matrix(dist(x)), 2)
print(K5); cat("choisie par :", colSums(K5), "\n"); cat("Wy =", (K5 / 2) %*% c(10, 20, 30, 40, 50), "\n")

cat("\n2. Les 48 chefs-lieux\n")
p <- read.csv("donnees/algerie/points_48.csv", colClasses = c(code = "character"), encoding = "UTF-8")
y <- read.csv("donnees/algerie/wilayas_2008.csv")$analphabetisme
D <- grand_cercle(p$lon_ville, p$lat_ville)
ligne <- function(k) {
  K <- plus_proches(D, k); r <- colSums(K); H <- D; diag(H) <- Inf
  c(k = k, reciproques = sum(K * t(K)) / 2, union = sum(K + t(K) > 0) / 2, choisie_max = max(r), jamais = sum(r == 0),
    plus_loin_km = round(max(apply(H, 1, function(h) sort(h)[k]))), moran = round(moran(K / k, y), 3))
}
print(as.data.frame(t(sapply(c(1:6, 8, 10), ligne))), row.names = FALSE)

if (requireNamespace("spdep", quietly = TRUE)) {
  cat("\n3. spdep, distances sur l'ellipsoide, k = 4\n")
  s <- spdep::knearneigh(cbind(p$lon_ville, p$lat_ville), k = 4, longlat = TRUE)$nn
  K <- plus_proches(D, 4)
  for (i in seq_len(48)) {
    a <- which(K[i, ] == 1)
    if (!setequal(a, s[i, ])) cat(p$code[i], ": sphere", p$code[setdiff(a, s[i, ])], ", ellipsoide", p$code[setdiff(s[i, ], a)], "\n")
  }
  cat("lignes identiques :", sum(sapply(seq_len(48), function(i) setequal(which(K[i, ] == 1), s[i, ]))), "sur 48\n")
} else cat("spdep absent : controle non fait\n")
