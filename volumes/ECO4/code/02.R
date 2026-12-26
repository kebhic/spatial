# ECO4, chapitre 2 : la vraisemblance d'un SAR. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO4/code/02.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- mat2listw(W, style = "W")
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
d <- data.frame(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a)), urb = w$urbanisation / 10, ana = w$analphabetisme / 10)
X <- cbind(1, d$urb, d$ana); om <- Re(eigen(W)$values); M <- diag(48) - X %*% solve(crossprod(X), t(X))
for (q in c("PME", "industrie", "eau")) {
  d$y <- d[[q]]; s <- lagsarlm(y ~ urb + ana, d, l); e0 <- M %*% d$y; e1 <- M %*% W %*% d$y
  # La vraisemblance profilee, a la main
  L <- function(r) sum(log(1 - r * om)) - 24 * log(sum((e0 - r * e1)^2)); r <- optimize(L, c(-1, .999), maximum = TRUE, tol = 1e-8)
  b <- sapply(list(c(-1, r$maximum), c(r$maximum, .999)), function(u) uniroot(function(z) L(z) - r$objective + qchisq(.95, 1) / 2, u)$root)
  g <- function(z) sum(e1 * (e0 - z * e1)) - sum((e0 - z * e1)^2) / 45 * sum(diag(M %*% W %*% solve(diag(48) - z * W)))
  cat(sprintf("%-10s lagsarlm : rho %.3f (%.3f), LR %.2f ; a la main : %.3f, profil [%.2f ; %.2f] ; ajuste %.2f\n", q, s$rho, s$rho.se, LR1.Sarlm(s)$statistic, r$maximum, b[1], b[2], uniroot(g, c(-.9, .99))$root))
}
