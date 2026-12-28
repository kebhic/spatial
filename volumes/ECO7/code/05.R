# ECO7, chapitre 5 : Durbin spatial en panel. Vraisemblance corrigee par changement de repere, horloge et tendances avec lm.
# Depuis la racine du depot :  Rscript volumes/ECO7/code/05.R
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); n <- 48
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1
W <- C / rowSums(C)
tab <- function(q, k, per) { q <- q[q$periode %in% per, ]; m <- tapply(q[[k]], list(q$periode, factor(q$code, levels = w$code)), sum); log(1000 * sweep(m, 2, w$population, "/")) }
p <- lire("pme/pme_48.csv"); a <- lire("pme/ansej_48.csv"); e <- lire("eau/credits_48.csv"); e$periode <- e$annee; D <- sort(unique(a$periode))
PME <- tab(p, "pme", paste0(2003:2022, "-12")); EAU <- tab(e, "consommation_kda", 2006:2017)

base <- function(m) qr.Q(qr(cbind(1, diag(m)[, -1])))[, -1]
sdm <- function(Y, X) {                                                          # dates en lignes, wilayas en colonnes
  Fn <- base(n); Ft <- base(nrow(Y)); Wt <- t(Fn) %*% W %*% Fn; r <- function(z) t(Ft) %*% z %*% Fn; y <- r(Y); v <- y %*% t(Wt); Z <- cbind(c(r(X)), c(r(X %*% t(W))))
  l <- function(z, rho) nrow(y) * as.numeric(determinant(diag(n - 1) - rho * Wt)$modulus) - length(y) / 2 * log(sum(lm.fit(z, c(y - rho * v))$residuals^2))
  o <- function(z) optimize(function(q) l(z, q), c(-.9, .95), maximum = TRUE, tol = 1e-8); s <- o(Z); c(s$maximum, lm.fit(Z, c(y - s$maximum * v))$coefficients, 2 * (s$objective - o(Z[, 1, drop = FALSE])$objective), 2 * (s$objective - l(Z, 0)))
}
cat("1. SDM a effets fixes : rho, moi, voisines, LR(theta = 0), LR(rho = 0)\n")
cat("   eau  ", sprintf("%.3f", sdm(PME[4:15, ], EAU)), "\n"); cat("   ansej", sprintf("%.3f", sdm(tab(p, "pme", D), tab(a, "projets", D))), "\n")

cat("2. L'horloge et les tendances, sans echo : coefficient des voisines et ecart-type par wilaya\n")
d <- data.frame(id = factor(rep(1:n, 12)), an = rep(1:12, each = n), x = c(t(EAU)), v = c(t(EAU %*% t(W)))); d$date <- factor(d$an)
est <- function(m, s) { d$y <- c(t(PME[(4:15) + s, ])); r <- lm(m, d); z <- resid(lm(update(m, v ~ . - v), d)); c(coef(r)["v"], sqrt(n / (n - 1) * sum(tapply(z * resid(r), d$id, sum)^2)) / sum(z^2)) }
for (s in -3:3) cat(sprintf("   PME decalees de %2d an(s) : %.3f (%.3f)\n", s, est(y ~ x + v + id + date, s)[1], est(y ~ x + v + id + date, s)[2]))
for (s in -3:3) { q <- est(y ~ x + v + id + date + id:an, s); cat(sprintf("   avec une tendance par wilaya, PME decalees de %2d an(s) : %.3f (%.3f)\n", s, q[1], q[2])) }
