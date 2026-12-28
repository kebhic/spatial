# ECO6, chapitre 6 : local ou global, avec spatialreg. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO6/code/06.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); n <- 48
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1
W <- C / rowSums(C); l <- mat2listw(W, style = "W"); I <- diag(n)
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
Y <- list(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a))); d <- data.frame(urb = w$urbanisation / 10, ana = w$analphabetisme / 10)

cat("1. Global moins local : ecart de vraisemblance (SAR et SLX : penalise)\n")
for (q in names(Y)) {
  d$y <- Y[[q]]; g <- y ~ urb + ana
  slx <- lm(y ~ urb + ana + lag.listw(l, urb) + lag.listw(l, ana), d); sar <- lagsarlm(g, d, l, method = "eigen", tol.solve = 1e-14)
  sdm <- lagsarlm(g, d, l, Durbin = TRUE, method = "eigen", tol.solve = 1e-14); sdem <- errorsarlm(g, d, l, Durbin = TRUE, method = "eigen", tol.solve = 1e-14)
  cat(sprintf("   %-10s SAR - SLX %+.2f ; SDM - SDEM %+.2f\n", q, logLik(sar) - logLik(slx) + 1, logLik(sdm) - logLik(sdem)))
  if (q == "industrie") { b <- coef(slx); S <- list(SLX = b[3] * I + b[5] * W, SAR = coef(sar)["ana"] * solve(I - sar$rho * W), SDM = solve(I - sdm$rho * W, coef(sdm)["ana"] * I + coef(sdm)["lag.ana"] * W)) }
}
cat("2. Industrie : wilayas a reunir pour couvrir 90 % de l'effet\n")
for (m in names(S)) { k <- apply(abs(S[[m]]), 2, function(x) sum(cumsum(sort(x, decreasing = TRUE)) < .9 * sum(x) - 1e-12) + 1); cat(sprintf("   %s : moyenne %.1f, de %d a %d ; Djelfa %d\n", m, mean(k), min(k), max(k), k[match("Djelfa", w$wilaya)])) }
