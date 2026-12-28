# ECO7, chapitre 7 : facteurs communs. Correlations, test CD, sensibilites, puis echo apres avoir retire la moyenne du pays ou des facteurs.
# Depuis la racine du depot :  Rscript volumes/ECO7/code/07.R
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); n <- 48
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1
W <- C / rowSums(C)
tab <- function(q, k, per) { q <- q[q$periode %in% per, ]; m <- tapply(q[[k]], list(q$periode, factor(q$code, levels = w$code)), sum); log(1000 * sweep(m, 2, w$population, "/")) }
e <- lire("eau/credits_48.csv"); e$periode <- e$annee; Y <- tab(lire("pme/pme_48.csv"), "pme", paste0(2003:2022, "-12")); etudes <- list(PME = Y, eau = tab(e, "consommation_kda", 2006:2017))
tare <- function(z) sweep(z - rowMeans(z), 2, colMeans(z)) + mean(z)
liens <- function(z) { r <- cor(z)[upper.tri(diag(n))]; c(mean(r), mean(abs(r)), sqrt(2 * nrow(z) / n / (n - 1)) * sum(r)) }
moran <- function(z) { z <- z - mean(z); sum(z * (W %*% z)) / sum(z^2) }

perp <- function(m, A) { q <- qr(cbind(1, A, diag(m))); k <- 1 + NCOL(A) * !is.null(A); qr.Q(q)[, (k + 1):m] }     # directions du temps perpendiculaires a la constante et a A
Fn <- perp(n, NULL); Wt <- t(Fn) %*% W %*% Fn
echo <- function(y, A = NULL, X = list()) {
  Ft <- perp(nrow(y), A); r <- function(z) t(Ft) %*% z %*% Fn; a <- r(y); v <- a %*% t(Wt); Z <- if (length(X)) sapply(X, function(z) c(r(z))) else NULL
  res <- function(p) if (is.null(Z)) c(a - p * v) else lm.fit(Z, c(a - p * v))$residuals
  l <- function(p) nrow(a) * as.numeric(determinant(diag(n - 1) - p * Wt)$modulus) - length(a) / 2 * log(sum(res(p)^2))
  o <- optimize(l, c(-.9, .95), maximum = TRUE, tol = 1e-8); c(o$maximum, 2 * (o$objective - l(0)))
}
for (k in names(etudes)) {
  Z <- etudes[[k]]; m <- rowMeans(Z); b <- apply(Z, 2, function(z) coef(lm(z ~ m))[2]); U <- svd(tare(Z))$u
  cat(k, ": correlation moyenne, sans le signe, test CD\n"); cat("   brut", sprintf("%.2f", liens(Z)), "; apres la tare", sprintf("%.2f", liens(tare(Z))), "\n")
  cat(sprintf("   sensibilites de %.2f a %.2f, Moran %.2f\n", min(b), max(b), moran(b)))
  R <- rbind(echo(Z), echo(Z, m), echo(Z, U[, 1]), echo(Z, U[, 1:2]), echo(Z, U[, 1:3])); cat("   rho (LR) : effets fixes, moyenne du pays, 1, 2 et 3 facteurs :", sprintf("%.2f (%.1f)", R[, 1], R[, 2]), "\n")
}
y <- Y[-1, ]; l <- Y[-20, ]; X <- list(l, l %*% t(W)); cat("PME avec l'elan : effets fixes, puis moyennes du pays :", sprintf("%.2f", c(echo(y, NULL, X)[1], echo(y, cbind(rowMeans(y), rowMeans(l)), X)[1])), "\n")
