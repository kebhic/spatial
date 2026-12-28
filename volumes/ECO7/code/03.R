# ECO7, chapitre 3 : effets aleatoires, avec nlme, spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO7/code/03.R
suppressPackageStartupMessages({library(nlme); library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); n <- 48
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1
W <- C / rowSums(C)
d <- merge(lire("pme/ansej_48.csv")[c("periode", "code", "projets")], lire("pme/pme_48.csv")[c("periode", "code", "pme")])
d$id <- match(d$code, w$code); d <- d[order(d$periode, d$id), ]; hab <- w$population[d$id] / 1000
d$x <- log(d$projets / hab); d$y <- log(d$pme / hab); d$date <- factor(d$periode); d$xm <- ave(d$x, d$id); nt <- nlevels(d$date)
d$urb <- w$urbanisation[d$id] / 10; d$ana <- w$analphabetisme[d$id] / 10

cat("1. Effets aleatoires, maximum de vraisemblance (nlme)\n")
for (m in list(y ~ x + date, y ~ x + xm + date, y ~ x + urb + ana + date, y ~ x + urb + ana + xm + date)) {
  r <- lme(m, random = ~ 1 | id, data = d, method = "ML"); v <- as.numeric(VarCorr(r)[, "StdDev"]); b <- fixef(r)
  cat(sprintf("   visages %.3f, reste %.3f, f %.3f :", v[1], v[2], v[2] / sqrt(nt * v[1]^2 + v[2]^2)), paste(setdiff(names(b), "(Intercept)")[!grepl("date", names(b)[-1])], sprintf("%.3f", b[!grepl("date|Inter", names(b))])), "\n")
}
cat("2. Deux dates seulement, 2007 et 2015\n")
e <- droplevels(d[d$periode %in% c("2007-12", "2015-12"), ]); cat(sprintf("   aleatoires %.3f ; fixes %.3f\n", fixef(lme(y ~ x + date, random = ~ 1 | id, data = e, method = "ML"))["x"], coef(lm(y ~ x + date + factor(id), e))["x"]))

cat("3. SAR a effets aleatoires : on tare en partie, puis lagsarlm\n")
suppressWarnings(L <- mat2listw(kronecker(diag(nt), W), style = "W"))
sar <- function(m, phi) { z <- d; for (k in c("y", "x", "urb", "ana", "xm")) z[[k]] <- d[[k]] - (1 - phi) * ave(d[[k]], d$id); lagsarlm(m, z, L, method = "eigen", tol.solve = 1e-15) }
for (m in list(y ~ x + urb + ana + date, y ~ x + urb + ana + xm + date)) {
  phi <- optimize(function(p) as.numeric(logLik(sar(m, p))) + n * log(p), c(.02, .3), maximum = TRUE, tol = 1e-3)$maximum; r <- sar(m, phi)
  cat(sprintf("   f %.2f, rho %.2f :", phi, r$rho), paste(names(coef(r))[!grepl("date|Inter|rho", names(coef(r)))], sprintf("%.2f", coef(r)[!grepl("date|Inter|rho", names(coef(r)))])), "\n")
}
