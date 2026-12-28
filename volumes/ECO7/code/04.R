# ECO7, chapitre 4 : vraisemblance directe (lagsarlm) et vraisemblance corrigee, par un changement de repere.
# Depuis la racine du depot :  Rscript volumes/ECO7/code/04.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); n <- 48
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1
W <- C / rowSums(C)
base <- function(m) { q <- qr.Q(qr(cbind(1, diag(m)[, -1]))); q[, -1] }          # m - 1 directions de longueur 1, toutes perpendiculaires a (1, ..., 1)
Fn <- base(n); Wt <- t(Fn) %*% W %*% Fn

corrige <- function(Y, X = NULL) {                                               # Y, X : dates en lignes, wilayas en colonnes
  Ft <- base(nrow(Y)); y <- t(Ft) %*% Y %*% Fn; v <- y %*% t(Wt); m <- length(y); T1 <- nrow(y); x <- if (is.null(X)) NULL else c(t(Ft) %*% X %*% Fn)
  net <- function(z) if (is.null(x)) c(z) else c(z) - x * sum(x * z) / sum(x^2)
  l <- function(r) T1 * as.numeric(determinant(diag(n - 1) - r * Wt)$modulus) - m / 2 * log(sum((net(y) - r * net(v))^2))
  r <- optimize(l, c(-.9, .95), maximum = TRUE, tol = 1e-8)$maximum
  c(rho = r, LR = 2 * (l(r) - l(0)), pente = if (is.null(x)) NA else sum(x * (y - r * v)) / sum(x^2))
}
direct <- function(Y, X = NULL) {
  nt <- nrow(Y); d <- data.frame(y = c(t(Y)), id = factor(rep(1:n, nt)), date = factor(rep(1:nt, each = n))); m <- y ~ id + date
  if (!is.null(X)) { d$x <- c(t(X)); m <- y ~ x + id + date }
  suppressWarnings(L <- mat2listw(kronecker(diag(nt), W), style = "W")); r <- lagsarlm(m, d, L, method = "eigen", tol.solve = 1e-15); c(rho = unname(r$rho), LR = unname(2 * (as.numeric(logLik(r)) - r$logLik_lm.model)))
}
tab <- function(q, k, per, hab) { q <- q[q$periode %in% per, ]; m <- tapply(q[[k]], list(q$periode, factor(q$code, levels = w$code)), sum); log(1000 * sweep(m, 2, hab, "/")) }
p <- lire("pme/pme_48.csv"); a <- lire("pme/ansej_48.csv"); e <- lire("eau/credits_48.csv"); e$periode <- e$annee; h <- w$population; D <- sort(unique(a$periode))
etudes <- list("PME, avec ANSEJ" = list(tab(p, "pme", D, h), tab(a, "projets", D, h)), "PME, 20 ans" = list(tab(p, "pme", paste0(2003:2022, "-12"), h), NULL), "credits d'eau" = list(tab(e, "consommation_kda", 2006:2017, h), NULL))
for (k in names(etudes)) { z <- etudes[[k]]; g <- direct(z[[1]], z[[2]]); r <- corrige(z[[1]], z[[2]]); cat(sprintf("%-16s direct : rho %.2f, LR %.1f ; corrige : rho %.2f, LR %.1f\n", k, g[1], g[2], r[1], r[2])) }
