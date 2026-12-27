# ECO4, chapitre 8 : zoomer ou marcher, et combien de voisins. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO4/code/08.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
marge <- function(cote, pas) { g <- seq(pas / 2, cote, by = pas); D <- as.matrix(dist(expand.grid(g, g))); c(nrow(D), sqrt(mean(exp(-D / 150)))) }
for (q in list(c(1000, 250), c(1000, 62.5), c(1000, 31.25), c(2000, 250), c(4000, 250), c(8000, 250))) { m <- marge(q[1], q[2]); cat(sprintf("cote %5.0f km, pas %6.2f km : %4.0f points, vraie marge de la moyenne %.3f\n", q[1], q[2], m[1], m[2])) }
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); i <- lire("pme/industrie_2014.csv"); g <- lire("algerie/points_48.csv"); g <- g[match(w$code, g$code), ]
d <- data.frame(y = log(1000 * i$emploi[match(w$code, i$code)] / w$population), urb = w$urbanisation / 10, ana = w$analphabetisme / 10)
o <- g$lon_ville * pi / 180; t <- g$lat_ville * pi / 180; D <- 2 * 6371 * asin(sqrt(sin(outer(t, t, "-") / 2)^2 + outer(cos(t), cos(t)) * sin(outer(o, o, "-") / 2)^2)); diag(D) <- Inf
for (k in c(1, 2, 4, 8, 16, 24)) { V <- t(apply(D, 1, function(v) as.numeric(rank(v) <= k))) / k; l <- suppressWarnings(mat2listw(V, style = "W")); m <- lagsarlm(y ~ urb + ana, d, l, interval = c(-.995, .995)); cat(sprintf("%2d voisins : influence estimee %.2f\n", k, m$rho)) }
