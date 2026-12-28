# ECO6, chapitre 7 : court terme et long terme des PME, avec spatialreg. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO6/code/07.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); n <- 48
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1
W <- C / rowSums(C)
p <- lire("pme/pme_48.csv"); L <- sapply(2003:2022, function(a) { q <- p[p$periode == paste0(a, "-12"), ]; log(1000 * q$pme[match(w$code, q$code)] / w$population) })

estime <- function(L) {                                   # L : wilayas en lignes, annees en colonnes
  net <- function(z) as.vector(z - rowMeans(z)); T <- ncol(L) - 1          # effets de wilaya ; les effets d'annee sont dans la formule
  d <- data.frame(y = net(L[, -1]), x = net(L[, -(T + 1)]), wx = net(W %*% L[, -(T + 1)]), an = factor(rep(1:T, each = n)))
  lagsarlm(y ~ x + wx + an, d, mat2listw(kronecker(diag(T), W), style = "W"), method = "eigen", tol.solve = 1e-14)
}
cat("PME : tau, rho, eta, court terme et long terme\n")
for (z in list(c(2003, 2022), c(2003, 2012), c(2012, 2022))) {
  m <- estime(L[, (z[1]:z[2]) - 2002]); b <- coef(m); r <- m$rho
  cat(sprintf("   %d-%d : tau %.3f, rho %.2f, eta %.3f ; court terme %.2f ; long terme %.1f ; moitie en %.1f ans\n", z[1], z[2], b["x"], r, b["wx"], 1 / (1 - r), 1 / (1 - r - b["x"] - b["wx"]), log(.5) / log((b["x"] + b["wx"]) / (1 - r))))
}
