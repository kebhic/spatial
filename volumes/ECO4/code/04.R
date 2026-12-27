# ECO4, chapitre 4 : marges de rho sans normalite. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO4/code/04.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- mat2listw(W, style = "W")
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
d <- data.frame(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a)), urb = w$urbanisation / 10, ana = w$analphabetisme / 10)
X <- cbind(1, d$urb, d$ana); M <- diag(48) - X %*% solve(crossprod(X), t(X)); tr <- function(m) sum(diag(m))
for (q in c("PME", "industrie", "eau")) {
  d$y <- d[[q]]; s <- lagsarlm(y ~ urb + ana, d, l); u <- residuals(s); s2 <- mean(u^2); u <- u / sqrt(s2); g <- mean(u^3); k <- mean(u^4) - 3
  A <- W %*% solve(diag(48) - s$rho * W); m <- M %*% A %*% X %*% coef(s)[2:4] / sqrt(s2); e <- diag(A) - mean(diag(A)); J <- sum(m^2) + tr(A %*% A) + tr(t(A) %*% A) - 2 * tr(A)^2 / 48
  cat(sprintf("%-10s rho %.3f ; asymetrie %.2f, aplatissement %.2f, Jarque-Bera %.2f ; lagsarlm %.4f, normal %.4f, corrige %.4f\n", q, s$rho, g, k, 8 * (g^2 + k^2 / 4), s$rho.se, 1 / sqrt(J), sqrt(J + k * sum(e^2) + 2 * g * sum(m * e)) / J))
}
# Une erreur de saisie : l'emploi industriel de Ghardaia multiplie par 10
d$y <- d$industrie; j <- which(w$wilaya == "Ghardaia"); d$y[j] <- d$y[j] + log(10); cat(sprintf("Ghardaia multipliee par 10 : rho %.2f\n", lagsarlm(y ~ urb + ana, d, l)$rho))
