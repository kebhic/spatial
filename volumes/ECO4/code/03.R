# ECO4, chapitre 3 : le log-determinant. Demande spdep, spatialreg et Matrix.
# Depuis la racine du depot :  Rscript volumes/ECO4/code/03.R
suppressPackageStartupMessages({library(spdep); library(spatialreg); library(Matrix)}); set.seed(403)
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- nb2listw(mat2listw(C, style = "B")$neighbours, style = "W")
for (r in c(.5, .8, .95)) cat(sprintf("48 wilayas, rho %.2f : %.3f\n", r, determinant(diag(48) - r * W)$modulus))
i <- lire("pme/industrie_2014.csv"); d <- data.frame(y = log(1000 * i$emploi[match(w$code, i$code)] / w$population), urb = w$urbanisation / 10, ana = w$analphabetisme / 10)
for (m in c("eigen", "Matrix", "LU", "Chebyshev", "MC")) cat(sprintf("lagsarlm, methode %-9s : rho %.3f\n", m, lagsarlm(y ~ urb + ana, d, l, method = m)$rho))
# Un damier de 10 000 cases, par la factorisation creuse
g <- nb2listw(cell2nb(100, 100), style = "B"); B <- as(g, "CsparseMatrix"); k <- rowSums(B)
cat(sprintf("damier de 100 sur 100, rho 0.90 : %.3f\n", determinant(Diagonal(x = k) - .9 * B)$modulus - sum(log(k))))
