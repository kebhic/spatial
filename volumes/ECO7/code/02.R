# ECO7, chapitre 2 : effets fixes de wilaya et de date, avec spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO7/code/02.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); n <- 48
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1
W <- C / rowSums(C)
d <- merge(lire("pme/ansej_48.csv")[c("periode", "code", "projets")], lire("pme/pme_48.csv")[c("periode", "code", "pme")])
d$id <- match(d$code, w$code); d <- d[order(d$periode, d$id), ]; hab <- w$population[d$id] / 1000
d$x <- log(d$projets / hab); d$y <- log(d$pme / hab); d$wilaya <- factor(d$id); d$date <- factor(d$periode); nt <- nlevels(d$date)
suppressWarnings(L <- mat2listw(kronecker(diag(nt), W), style = "W"))
modeles <- list(aucun = y ~ x, wilaya = y ~ x + wilaya, date = y ~ x + date, "wilaya et date" = y ~ x + wilaya + date)

cat("1. Pente avec des indicatrices, ecart-type par wilaya, puis SAR\n")
for (k in names(modeles)) {
  m <- lm(modeles[[k]], d); z <- if (k == "aucun") d$x - mean(d$x) else resid(lm(update(modeles[[k]], x ~ . - x), d))
  s <- sqrt(n / (n - 1) * sum(tapply(z * resid(m), d$id, sum)^2)) / sum(z^2)
  g <- lagsarlm(modeles[[k]], d, L, method = "eigen", tol.solve = 1e-15)
  cat(sprintf("   %-14s pente %5.2f (%.3f) ; SAR : rho %.2f, pente %5.2f\n", k, coef(m)["x"], s, g$rho, coef(g)["x"]))
}
cat("2. La meme pente en tarant a la main\n")
tare <- function(v) v - ave(v, d$id) - ave(v, d$date) + mean(v)
cat(sprintf("   %.4f avec indicatrices ; %.4f apres la tare\n", coef(lm(modeles[[4]], d))["x"], coef(lm(tare(y) ~ 0 + tare(x), d))))
