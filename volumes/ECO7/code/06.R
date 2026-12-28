# ECO7, chapitre 6 : panels dynamiques. Vraisemblance corrigee par changement de repere, puis instrument d'Anderson et Hsiao.
# Depuis la racine du depot :  Rscript volumes/ECO7/code/06.R
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); n <- 48
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1
W <- C / rowSums(C)
tab <- function(q, k, per) { q <- q[q$periode %in% per, ]; m <- tapply(q[[k]], list(q$periode, factor(q$code, levels = w$code)), sum); log(1000 * sweep(m, 2, w$population, "/")) }
e <- lire("eau/credits_48.csv"); e$periode <- e$annee; Y <- tab(lire("pme/pme_48.csv"), "pme", paste0(2003:2022, "-12")); X <- tab(e, "consommation_kda", 2006:2017)

base <- function(m, pente = FALSE) { k <- 1 + pente; b <- cbind(1, if (pente) 1:m, diag(m)); q <- qr(b); qr.Q(q)[, (k + 1):m] }    # directions perpendiculaires a la constante (et a la tendance)
modele <- function(y, XS = list(), pente = FALSE) {
  Fn <- base(n); Ft <- base(nrow(y), pente); Wt <- t(Fn) %*% W %*% Fn; r <- function(z) t(Ft) %*% z %*% Fn; a <- r(y); v <- a %*% t(Wt); Z <- if (length(XS)) sapply(XS, function(z) c(r(z))) else NULL
  res <- function(rho) if (is.null(Z)) c(a - rho * v) else lm.fit(Z, c(a - rho * v))$residuals
  l <- function(rho) nrow(a) * as.numeric(determinant(diag(n - 1) - rho * Wt)$modulus) - length(a) / 2 * log(sum(res(rho)^2))
  o <- optimize(l, c(-.9, .95), maximum = TRUE, tol = 1e-8); c(o$maximum, 2 * (o$objective - l(0)), if (!is.null(Z)) lm.fit(Z, c(a - o$maximum * v))$coefficients)
}
ecr <- function(n, z) cat(sprintf("   %-26s", n), sprintf("%.3f", z), "\n"); V <- function(z) z %*% t(W); y <- Y[-1, ]; l <- Y[-20, ]
cat("1. PME : rho, LR(rho = 0), puis tau et eta\n"); ecr("sans elan", modele(y)); ecr("avec elan", modele(y, list(l, V(l)))); ecr("elan et pentes", modele(y, list(l, V(l)), TRUE))
cat("2. La piste de l'eau : rho, LR, tau, eta, moi, voisines\n")
for (k in 0:1) { a <- Y[(4:15) + k, ]; b <- Y[(3:14) + k, ]; ecr(c("meme annee", "un an apres")[k + 1], modele(a, list(b, V(b), X, V(X)))) }
ecr("un an apres, avec pentes", modele(a, list(b, V(b), X, V(X)), TRUE))
cat("3. Instrument : tau, puis force F\n"); D <- diff(Y); ce <- function(z) c(z - rowMeans(z)); dy <- ce(D[-1, ]); dx <- ce(D[-19, ]); z <- ce(Y[1:18, ])
ecr("niveau d'il y a deux ans", c(sum(z * dy) / sum(z * dx), summary(lm(dx ~ 0 + z))$fstatistic[1] * (length(z) - 19) / (length(z) - 1)))
