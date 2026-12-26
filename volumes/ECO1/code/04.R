# ECO1, chapitre 4 : simultaneite. R de base, puis controle avec spatialreg s'il est installe.
# Depuis la racine du dépôt :  Rscript volumes/ECO1/code/04.R
cat("1. Deux communes (exemple invente)\n"); A <- rbind(c(1, -.5), c(-.5, 1))
cat("equilibre :", solve(A, c(3, 6)), "  apres un choc de 3 en A :", solve(A, c(6, 6)), "\n")

cat("\n2. Paires de communes, intensite 0,5\n"); set.seed(4); e <- matrix(rnorm(2e6), 2); r <- .5; y <- solve(rbind(c(1, -r), c(-r, 1)), e)
cat("pente ordinaire :", round(sum(y[1, ] * y[2, ]) / sum(y[2, ]^2), 3), "\n")

cat("\n3. Les 48 wilayas\n")
w <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character")); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C)
y <- w$analphabetisme; u <- w$urbanisation; Wy <- as.vector(W %*% y); Wu <- as.vector(W %*% u); WWu <- as.vector(W %*% Wu)
cat("moindres carres :\n"); print(round(coef(summary(lm(y ~ Wy + u)))[2:3, 1:2], 3))
etape1 <- lm(Wy ~ u + Wu + WWu); cat("force des instruments : F =", round(anova(lm(Wy ~ u), etape1)$F[2], 2), "\n"); cat("deux etapes :", round(coef(lm(y ~ fitted(etape1) + u))[2:3], 3), "\n")
om <- Re(eigen(W)$values); f0 <- resid(lm(y ~ u)); f1 <- resid(lm(Wy ~ u)); L <- function(r) -24 * log(mean((f0 - r * f1)^2)) + sum(log(1 - r * om))
cat("maximum de vraisemblance :", round(optimize(L, c(-.9, .99), maximum = TRUE, tol = 1e-8)$maximum, 3), "\n")
if (requireNamespace("spatialreg", quietly = TRUE)) {
  lw <- spdep::mat2listw(C, style = "W"); m <- spatialreg::lagsarlm(analphabetisme ~ urbanisation, w, lw); s <- summary(spatialreg::stsls(analphabetisme ~ urbanisation, w, lw))
  cat("spatialreg : vraisemblance", round(c(m$rho, m$rho.se), 3), "; deux etapes", round(s$Coef[1, 1:2], 3), "\n")
} else cat("spatialreg absent : controle non fait\n")
