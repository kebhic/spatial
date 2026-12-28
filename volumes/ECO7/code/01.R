# ECO7, chapitre 1 : des coupes repetees au panel, avec spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO7/code/01.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); n <- 48
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1
W <- C / rowSums(C); l <- mat2listw(W, style = "W")
p <- lire("pme/pme_48.csv"); p <- p[substr(p$periode, 6, 7) == "12", ]; e <- lire("eau/credits_48.csv")
P <- data.frame(id = match(p$code, w$code), an = as.integer(substr(p$periode, 1, 4)), y = p$pme)
E <- aggregate(consommation_kda ~ code + annee, e, sum); E <- data.frame(id = match(E$code, w$code), an = E$annee, x = E$consommation_kda)
P$y <- log(1000 * P$y / w$population[P$id]); E$x <- log(1000 * E$x / w$population[E$id])

cat("1. Trois etages, en %\n")
for (k in 1:2) { d <- list(P, E)[[k]]; names(d)[3] <- "v"; s <- anova(lm(v ~ factor(id) + factor(an), d))[["Sum Sq"]]; cat(sprintf("   %s : entre wilayas %.1f, entre annees %.1f, reste %.1f\n", c("PME", "eau")[k], 100 * s[1] / sum(s), 100 * s[2] / sum(s), 100 * s[3] / sum(s))) }

cat("2. Eau et PME, 2006 a 2017 : tout, entre, reste\n")
d <- merge(P, E); m <- aggregate(cbind(y, x) ~ id, d, mean)
cat(sprintf("   %.3f ; %.3f ; %.3f\n", coef(lm(y ~ x, d))[2], coef(lm(y ~ x, m))[2], coef(lm(y ~ x + factor(id) + factor(an), d))[2]))

cat("3. PME et analphabetisme : ecart-type naif, puis par wilaya\n")
P$ana <- w$analphabetisme[P$id] / 10; P$urb <- w$urbanisation[P$id] / 10; r <- lm(y ~ ana + factor(an), P); a <- P$ana - mean(P$ana); g <- tapply(a * resid(r), P$id, sum)
cat(sprintf("   pente %.3f ; %.3f ; %.3f\n", coef(r)[2], summary(r)$coefficients[2, 2], sqrt(n / (n - 1) * sum(g^2)) / sum(a^2)))

cat("4. SAR : rho en 2003, 2012, 2022, puis les 20 annees ensemble\n")
P <- P[order(P$an, P$id), ]; rho <- sapply(c(2003, 2012, 2022), function(t) lagsarlm(y ~ urb + ana, P[P$an == t, ], l, method = "eigen", tol.solve = 1e-14)$rho)
suppressWarnings(L <- mat2listw(kronecker(diag(20), W), style = "W")); ens <- lagsarlm(y ~ urb + ana + factor(an), P, L, method = "eigen", tol.solve = 1e-14)$rho
cat("  ", sprintf("%.2f", c(rho, ens)), "\n")
