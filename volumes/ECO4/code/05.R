# ECO4, chapitre 5 : doubles moindres carres spatiaux. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO4/code/05.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- nb2listw(mat2listw(C, style = "B")$neighbours, style = "W")
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
d <- data.frame(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a)), urb = w$urbanisation / 10, ana = w$analphabetisme / 10)
X <- as.matrix(d[, c("urb", "ana")]); H <- cbind(W %*% X, W %*% W %*% X)
for (q in c("PME", "industrie", "eau")) {
  d$y <- d[[q]]; m <- lagsarlm(y ~ urb + ana, d, l); s <- stsls(y ~ urb + ana, d, l, W2X = TRUE); Wy <- drop(W %*% d$y)
  F <- anova(lm(Wy ~ X), lm(Wy ~ X + H))$F[2]
  # Anderson-Rubin : on essaie chaque rho, et on garde ceux que le test de Fisher ne refuse pas
  g <- seq(-1, 3, .002); ok <- g[sapply(g, function(r) { z <- d$y - r * Wy; anova(lm(z ~ X), lm(z ~ X + H))$`Pr(>F)`[2] > .05 })]
  cat(sprintf("%-10s vraisemblance %.2f ; stsls %.2f (%.2f) ; F %.1f ; Anderson-Rubin de %.2f a %.2f\n", q, m$rho, coef(s)[1], sqrt(diag(s$var))[1], F, min(ok), max(ok)))
}
