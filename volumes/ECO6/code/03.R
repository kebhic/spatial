# ECO6, chapitre 3 : le retour, avec spatialreg. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO6/code/03.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character")); n <- 48
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; s <- rowSums(C); W <- C / s; l <- mat2listw(W, style = "W")
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
Y <- list(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a))); d <- data.frame(urb = w$urbanisation / 10, ana = w$analphabetisme / 10)
cat("Retour = effet direct moins beta (analphabetisme)\n")
for (q in names(Y)) for (z in c("SAR", "SDM")) { d$y <- Y[[q]]; m <- lagsarlm(y ~ urb + ana, d, l, Durbin = z == "SDM", method = "eigen", tol.solve = 1e-14); b <- coef(m)["ana"]; e <- impacts(m, listw = l)$direct[2]; cat(sprintf("  %-10s %s  rho %.2f  beta %.3f  direct %.3f  retour %+.3f (%+.0f %%)\n", q, z, m$rho, b, e, e - b, 100 * (e / b - 1))); if (q == "industrie" && z == "SAR") r <- m$rho }
g <- 100 * (diag(invIrM(l$neighbours, r, glist = l$weights, style = "W")) - 1); o <- order(-g); k <- c(o[1:3], o[47:48])
cat("Industrie, SAR, retour par wilaya (%) :", paste(w$wilaya[k], sprintf("%.1f", g[k]), collapse = ", "), sprintf("; moyenne %.1f\n", mean(g)))
cat(sprintf("Correlation du retour avec mon nombre de voisines %.2f, avec la moyenne des 1/s de mes voisines %.2f\n", cor(g, s), cor(g, lag.listw(l, 1 / s))))
