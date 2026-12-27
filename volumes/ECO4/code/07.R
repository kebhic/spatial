# ECO4, chapitre 7 : variances inegales et erreurs robustes. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO4/code/07.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- nb2listw(mat2listw(C, style = "B")$neighbours, style = "W")
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
d <- data.frame(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a)), urb = w$urbanisation / 10, ana = w$analphabetisme / 10, lp = log(w$population))
g <- lire("algerie/points_48.csv"); g <- g[match(w$code, g$code), ]; o <- g$lon_ville * pi / 180; t <- g$lat_ville * pi / 180; D <- 2 * 6371 * asin(sqrt(sin(outer(t, t, "-") / 2)^2 + outer(cos(t), cos(t)) * sin(outer(o, o, "-") / 2)^2))
X <- cbind(1, d$urb, d$ana); M <- diag(48) - X %*% solve(crossprod(X), t(X)); H <- M %*% cbind(W %*% X[, -1], W %*% W %*% X[, -1])
# moments a diagonale nulle : on retire D pour que diag(M(P - D)M) = 0
B <- lapply(list(W, W %*% W), function(P) { Q <- M %*% P %*% M; Q <- (Q + t(Q)) / 2; Q - M %*% diag(drop(solve(M * M, diag(Q)))) %*% M })
Z <- cbind(X, W %*% X[, -1])
for (q in c("PME", "industrie", "eau")) {
  d$y <- y <- d[[q]]; m <- lagsarlm(y ~ urb + ana, d, l); k <- bptest.Sarlm(m, varformula = ~ lp, data = d)
  e <- function(r) drop(M %*% (y - r * W %*% y)); J <- function(r, s) { u <- e(r); g <- sapply(B, function(b) sum(u * (b %*% u))); z <- crossprod(H, u); drop(g %*% solve(outer(1:2, 1:2, Vectorize(function(i, j) 2 * sum(B[[i]] * B[[j]] * outer(s, s)))), g) + crossprod(z, solve(crossprod(H * s, H), z))) }
  r <- coef(m)[["rho"]]; for (t in 1:40) { s <- e(r)^2 / diag(M); r <- optimize(J, c(-.99, .99), s = s, tol = 1e-9)$minimum }
  L <- solve(crossprod(Z), t(Z)); b <- L %*% y; u <- drop(y - Z %*% b); K <- pmax(1 - D / 300, 0); hc <- sqrt(rowSums(L^2 %*% diag(u^2 / (1 - rowSums(Z * t(L)))))); co <- sqrt(diag(L %*% (outer(u, u) * K) %*% t(L)))
  cat(sprintf("%-10s Koenker %.1f (p = %.3f) ; moments robustes %.2f ; SLX, analphabetisme des voisines %.2f, White %.2f, Conley 300 km %.2f\n", q, k$statistic, k$p.value, r, b[5], hc[5], co[5]))
}
