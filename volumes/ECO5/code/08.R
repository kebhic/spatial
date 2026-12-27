# ECO5, chapitre 8 : quelques matrices, et l'examen (une wilaya cachee, puis ses voisines). Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO5/code/08.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
paires <- function(f) read.csv(file.path("donnees/algerie", f), colClasses = c(code_i = "character", code_j = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- paires("contiguite_48.csv"); r <- paires("routes_48.csv"); n <- 48
C <- V <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; ij <- cbind(match(r$code_i, w$code), match(r$code_j, w$code)); V[ij] <- r$km_vol; V[ij[, 2:1]] <- r$km_vol; diag(V) <- Inf
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
Y <- list(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a))); X <- cbind(1, w$urbanisation / 10, w$analphabetisme / 10)
six <- t(apply(V, 1, function(d) as.numeric(rank(d, ties.method = "first") <= 6))); M <- list(contiguite = C, six_proches = six, seuil_722 = (V <= 722) * 1, inverse_carre = V^-2)
cat("Effet total de l'analphabetisme et probabilite critique des voisines\n")
for (k in names(M)) { W <- M[[k]] / rowSums(M[[k]]); l <- mat2listw(W, style = "W"); for (q in names(Y)) { d <- data.frame(y = Y[[q]], u = X[, 2], a = X[, 3], vu = drop(W %*% X[, 2]), va = drop(W %*% X[, 3])); m0 <- lm(y ~ u + a, d); m1 <- lm(y ~ u + a + vu + va, d); s <- lagsarlm(y ~ u + a, d, l, method = "eigen")
  cat(sprintf("  %-14s %-10s SLX %.2f (p %.4f) ; SAR %.2f, rho %.2f\n", k, q, sum(coef(m1)[c("a", "va")]), anova(m0, m1)[2, 6], coef(s)["a"] / (1 - s$rho), s$rho)) } }
W <- C / rowSums(C); XL <- cbind(X, W %*% X[, -1])
examen <- function(y, X, modele, cache) { e <- sapply(1:n, function(i) { vu <- which(!cache[i, ])
  g <- function(r, tout = FALSE) { A <- solve(diag(n) - r * W); O <- tcrossprod(A); Z <- if (modele == "SAR") A %*% X else X; R <- chol(O[vu, vu]); Zs <- backsolve(R, Z[vu, ], transpose = TRUE); ys <- backsolve(R, y[vu], transpose = TRUE); b <- qr.solve(Zs, ys); u <- ys - Zs %*% b; if (tout) sum(Z[i, ] * b) + sum(O[i, vu] * backsolve(R, u)) else -length(vu) / 2 * log(sum(u^2)) - sum(log(diag(R))) }
  y[i] - (if (modele == "lm") sum(X[i, ] * qr.solve(X[vu, ], y[vu])) else { s <- seq(-.9, .9, .1); r0 <- s[which.max(sapply(s, g))]; g(optimize(g, pmin(pmax(r0 + c(-.1, .1), -.9), .9), maximum = TRUE)$maximum, TRUE) }) }); sqrt(mean(e^2)) }
seule <- diag(n) > 0; vois <- seule | C > 0
cat("Erreur moyenne de prevision (contiguite)\n")
for (q in names(Y)) for (c in c("elle seule", "et ses voisines")) { h <- if (c == "elle seule") seule else vois; y <- Y[[q]]; cat(sprintf("  %-10s %-16s regression %.3f, SLX %.3f, SAR %.3f, SEM %.3f\n", q, c, examen(y, X, "lm", h), examen(y, XL, "lm", h), examen(y, X, "SAR", h), examen(y, X, "SEM", h))) }
