# ECO4, chapitre 9 : un petit banc d'essai avec spatialreg. Demande spdep et spatialreg, quelques minutes.
# Depuis la racine du depot :  Rscript volumes/ECO4/code/09.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- nb2listw(mat2listw(C, style = "B")$neighbours, style = "W")
i <- lire("pme/industrie_2014.csv"); d <- data.frame(y = log(1000 * i$emploi[match(w$code, i$code)] / w$population), urb = w$urbanisation / 10, ana = w$analphabetisme / 10)
m <- lagsarlm(y ~ urb + ana, d, l); mu <- drop(cbind(1, d$urb, d$ana) %*% coef(m)[-1]); s <- sqrt(m$s2)
essai <- function(vrai) { d$y <- solve(diag(48) - vrai * W, mu + s * rnorm(48)); a <- lagsarlm(y ~ urb + ana, d, l); b <- stsls(y ~ urb + ana, d, l); p <- lagsarlm(y ~ urb + ana, d, l, Durbin = TRUE); c(a$rho, a$rho.se, coef(b)[1], sqrt(diag(b$var))[1], p$rho, p$rho.se) }
set.seed(9)
for (vrai in c(0.5, 0)) { R <- replicate(300, essai(vrai)); for (k in 1:3) { r <- R[2 * k - 1, ]; e <- R[2 * k, ]; cat(sprintf("vraie influence %.1f, %-22s : mediane %.2f, justes %.0f %%, declare une influence %.0f %%\n", vrai, c("vraisemblance", "instruments", "vraisemblance prudente")[k], median(r), 100 * mean(abs(r - vrai) < 1.96 * e), 100 * mean(abs(r) > 1.96 * e))) } }
