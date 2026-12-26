# ECO3, chapitre 3 : le SAR. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO3/code/03.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
R4 <- matrix(c(0, .5, 0, .5, .5, 0, .5, 0, 0, .5, 0, .5, .5, 0, .5, 0), 4); cat("1. Quatre villages :", round(6 * solve(diag(4) - .5 * R4)[, 1], 3), "\n")
w <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character")); i <- read.csv("donnees/pme/industrie_2014.csv", colClasses = c(code = "character")); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- mat2listw(W, style = "W")
d <- data.frame(y = log(1000 * i$emploi[match(w$code, i$code)] / w$population), urb = w$urbanisation / 10, anal = w$analphabetisme / 10)
m <- lagsarlm(y ~ urb + anal, d, l); cat(sprintf("\n2. rho = %.2f (%.2f) ; urb %.2f (%.2f) ; anal %.2f (%.2f)\n", m$rho, m$rho.se, coef(m)["urb"], m$rest.se["urb"], coef(m)["anal"], m$rest.se["anal"]))
set.seed(33); I <- impacts(m, listw = l, R = 20000); print(I); s <- summary(I, short = TRUE); q <- function(z) round(quantile(z, c(.025, .975)), 2)
for (k in c("direct", "indirect", "total")) cat(sprintf("anal, %-8s intervalle %.2f a %.2f\n", k, q(I$sres[[k]][, 2])[1], q(I$sres[[k]][, 2])[2]))
V <- invIrW(l, m$rho); cat(sprintf("moyenne de la diagonale de V : %.3f\n", mean(diag(V)))); p <- lagsarlm(y ~ urb + anal, d, l, Durbin = TRUE); cat("\n3. Durbin, pour comparer\n"); print(impacts(p, listw = l))
