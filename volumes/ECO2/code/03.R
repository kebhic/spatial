# ECO2, chapitre 3 : distances, seuils et distance inverse. R de base, puis contrôle avec spdep s'il est installé.
# Depuis la racine du dépôt :  Rscript volumes/ECO2/code/03.R
options(digits = 4)
R <- 6371                                       # rayon moyen de la Terre, en km

grand_cercle <- function(lon, lat) {            # matrice des distances en km, coordonnees en degres
  l <- lon * pi / 180; p <- lat * pi / 180
  h <- sin(outer(p, p, "-") / 2)^2 + outer(cos(p), cos(p)) * sin(outer(l, l, "-") / 2)^2
  2 * R * asin(sqrt(h))
}
normaliser <- function(M) {
  s <- rowSums(M); if (any(s == 0)) stop("un territoire n'a aucun voisin"); M / s
}
par_seuil <- function(D, s) { B <- (D <= s) * 1; diag(B) <- 0; B }
puissance <- function(D, a) { M <- D^(-a); diag(M) <- 0; M }
moran     <- function(W, y) { z <- y - mean(y); length(y) / sum(W) * sum(z * (W %*% z)) / sum(z^2) }

cat("1. Trois villes, distances 5, 3 et 4 (exemple invente)\n")
D3 <- as.matrix(dist(rbind(A = c(0, 0), B = c(3, 4), C = c(3, 0)))); y3 <- c(10, 20, 40)
for (a in 1:2) { W <- normaliser(puissance(D3, a)); cat("alpha =", a, "\n"); print(W); cat("Wy =", W %*% y3, "\n") }

cat("\n2. Les 48 chefs-lieux\n")
p <- read.csv("donnees/algerie/points_48.csv", colClasses = c(code = "character"), encoding = "UTF-8")
y <- read.csv("donnees/algerie/wilayas_2008.csv")$analphabetisme
D <- grand_cercle(p$lon_ville, p$lat_ville)
H <- D; diag(H) <- Inf
cat("Alger - Blida :", D[p$code == "16", p$code == "09"], "km\n")
cat("seuil sans territoire isole :", max(apply(H, 1, min)), "km\n")

cat("\n3. Effet du seuil\n")
s <- c(50, 100, 150, 200, 300, 500, 722)
v <- sapply(s, function(x) rowSums(par_seuil(D, x)))
print(data.frame(seuil = s, liens = colSums(v) / 2, moyenne = colMeans(v), maximum = apply(v, 2, max), isolees = colSums(v == 0)), row.names = FALSE)

cat("\n4. Effet de la puissance\n")
for (a in c(0.5, 1, 2, 3, 4)) {
  W <- normaliser(puissance(D, a)); w <- W[p$code == "06", ]
  cat("alpha =", a, ": Moran", round(moran(W, y), 3), ", voisines equivalentes de Bejaia", round(1 / sum(w^2), 1), "\n")
}
if (requireNamespace("spdep", quietly = TRUE)) {
  lw <- spdep::mat2listw(normaliser(puissance(D, 2)), style = "W")
  I  <- spdep::moran(y, lw, 48, spdep::Szero(lw))$I
  cat("ecart avec spdep, alpha = 2 :", format(abs(I - moran(normaliser(puissance(D, 2)), y)), digits = 1), "\n")
} else cat("spdep absent : controle non fait\n")
