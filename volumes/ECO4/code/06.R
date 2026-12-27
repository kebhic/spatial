# ECO4, chapitre 6 : moments generalises. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO4/code/06.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- nb2listw(mat2listw(C, style = "B")$neighbours, style = "W")
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
d <- data.frame(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a)), urb = w$urbanisation / 10, ana = w$analphabetisme / 10)
X <- cbind(1, d$urb, d$ana); M <- diag(48) - X %*% solve(crossprod(X), t(X)); H <- M %*% cbind(W %*% X[, -1], W %*% W %*% X[, -1]); tr <- function(A) sum(diag(A))
# moments quadratiques : W et W2, corriges pour que tr(MP) = 0
B <- lapply(list(W, W %*% W), function(P) { B <- M %*% (P - tr(M %*% P) / 45 * diag(48)) %*% M; (B + t(B)) / 2 })
Om <- 2 * outer(1:2, 1:2, Vectorize(function(i, j) sum(B[[i]] * B[[j]])))
for (q in c("PME", "industrie", "eau")) {
  y <- d[[q]]; e <- function(r) drop(M %*% (y - r * W %*% y)); s2 <- sum(e(0)^2) / 45
  J <- function(r, lin) { u <- e(r); g <- sapply(B, function(b) sum(u * (b %*% u))); k <- drop(g %*% solve(Om, g)) / s2^2; if (lin) { z <- crossprod(H, u); k <- k + drop(crossprod(z, solve(crossprod(H), z))) / s2 }; k }
  res <- sapply(c(FALSE, TRUE), function(lin) { s2 <<- sum(e(0)^2) / 45; for (t in 1:6) { o <- optimize(J, c(-.99, .99), lin = lin, tol = 1e-8); s2 <<- sum(e(o$minimum)^2) / 45 }; c(o$minimum, J(o$minimum, lin)) })
  d$y <- y; g <- GMerrorsar(y ~ urb + ana, d, l); m <- errorsarlm(y ~ urb + ana, d, l)
  cat(sprintf("%-10s SAR : carte %.2f ; ensemble %.2f, J = %.1f (p = %.3f) | SEM : lambda par GMerrorsar %.2f, par vraisemblance %.2f\n", q, res[1, 1], res[1, 2], res[2, 2], pchisq(res[2, 2], 5, lower.tail = FALSE), g$lambda, m$lambda))
}
