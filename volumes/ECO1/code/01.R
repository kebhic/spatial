# ECO1, chapitre 1 : quand les moindres carres oublient la carte. R de base, puis controle avec spdep et spatialreg s'ils sont installes.
# Depuis la racine du dépôt :  Rscript volumes/ECO1/code/01.R
cat("1. Cinq villes (exemple invente)\n")
v <- data.frame(x = c(1, 3, 2, 3, 1), y = c(14, 17, 14, 15, 10)); m <- lm(y ~ x, v); print(round(coef(summary(m)), 3)); cat("residus :", round(residuals(m), 3), "\n")
W5 <- matrix(0, 5, 5); W5[cbind(1:4, 2:5)] <- W5[cbind(2:5, 1:4)] <- 1; W5 <- W5 / rowSums(W5)
moran <- function(W, z) length(z) / sum(W) * sum(z * (W %*% z)) / sum(z^2)
cat("Moran de y :", round(moran(W5, v$y - mean(v$y)), 3), "  des residus :", round(moran(W5, residuals(m)), 3), "\n")

cat("\n2. Les 48 wilayas\n")
w <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character")); w$zone <- factor(w$zone, c("Hauts-Plateaux", "Nord", "Sud"))
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C)
M <- list(moyenne = lm(analphabetisme ~ 1, w), urbanisation = lm(analphabetisme ~ urbanisation, w), zones = lm(analphabetisme ~ urbanisation + zone, w))
for (k in names(M)) { cat("\n", k, ": R2 =", round(summary(M[[k]])$r.squared, 3), ", Moran des residus =", round(moran(W, residuals(M[[k]])), 3), "\n"); print(round(coef(summary(M[[k]]))[, 1:3, drop = FALSE], 3)) }

cat("\n3. Deux variables sans lien, dependance 0,5 et 0,9 (donnees simulees)\n"); set.seed(1)
for (r in c(.5, .9)) { G <- solve(diag(48) - r * W); p <- replicate(4000, { a <- c(G %*% rnorm(48)); b <- c(G %*% rnorm(48)); summary(lm(a ~ b))$coefficients[2, 4] }); cat("dependance", r, ": pente jugee significative dans", round(100 * mean(p < .05), 1), "% des cas\n") }

if (requireNamespace("spatialreg", quietly = TRUE)) {
  cat("\n4. spdep et spatialreg\n"); l <- spdep::mat2listw(C, style = "W")
  for (k in names(M)) { q <- spdep::lm.morantest(M[[k]], l); cat(k, ": z =", round(q$statistic, 2), ", p =", signif(q$p.value, 2), "\n") }
  for (k in 2:3) { s <- spatialreg::errorsarlm(formula(M[[k]]), w, l); cat(names(M)[k], ", erreurs spatiales : dependance", round(s$lambda, 3), ", pente", round(s$coefficients[[2]], 3), ", ecart-type", round(s$rest.se[[2]], 3), "\n") }
} else cat("spatialreg absent : controle non fait\n")
