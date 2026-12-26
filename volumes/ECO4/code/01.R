# ECO4, chapitre 1 : moindres carres et vraisemblance dans un SAR. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO4/code/01.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- mat2listw(W, style = "W")
# L'echo : part du choc d'une wilaya dans la moyenne de ses voisines
e <- diag(W %*% solve(diag(48) - 0.5 * W)); names(e) <- w$wilaya
cat("echo moyen", sprintf("%.3f", mean(e)), ";", paste(names(sort(-e))[1:3], sprintf("%.2f", sort(e, decreasing = TRUE)[1:3]), collapse = ", "), "\n")
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
d <- data.frame(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a)), urb = w$urbanisation / 10, ana = w$analphabetisme / 10)
for (q in c("PME", "industrie", "eau")) {
  d$y <- d[[q]]; d$Wy <- drop(W %*% d$y); m <- lm(y ~ Wy + urb + ana, d); s <- lagsarlm(y ~ urb + ana, d, l); k <- summary(m)$coefficients
  cat(sprintf("%-10s moindres carres : rho %.2f (%.2f), total %.2f ; vraisemblance : rho %.2f, total %.2f\n", q, k[2, 1], k[2, 2], coef(m)[4] / (1 - coef(m)[2]), s$rho, coef(s)[4] / (1 - s$rho)))
}
