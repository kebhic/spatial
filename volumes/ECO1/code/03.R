# ECO1, chapitre 3 : trois canaux d'interaction. R de base, puis controle avec spatialreg s'il est installe.
# Depuis la racine du dépôt :  Rscript volumes/ECO1/code/03.R
cat("1. Trois villes (exemple invente)\n")
W3 <- rbind(c(0, 1, 0), c(.5, 0, .5), c(0, 1, 0)); V3 <- solve(diag(3) - .5 * W3); a <- c(1, 0, 0)
cat("canal y       :", round(6 * V3 %*% a, 3), "\ncanal X       :", 6 * a + 4 * W3 %*% a, "\ncanal erreurs :", 6 * a, "\n")

cat("\n2. Les 48 wilayas\n")
w <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character")); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C)
y <- w$analphabetisme; X <- cbind(1, w$urbanisation); n <- 48; om <- Re(eigen(W)$values)
vrais <- function(r, canal) { A <- diag(n) - r * W; q <- lm.fit(if (canal == "e") A %*% X else X, A %*% y); -n / 2 * (log(2 * pi * mean(q$residuals^2)) + 1) + sum(log(1 - r * om)) }
for (canal in c("y", "e")) { o <- optimize(vrais, c(-.95, .99), canal = canal, maximum = TRUE, tol = 1e-8); A <- diag(n) - o$maximum * W; b <- lm.fit(if (canal == "e") A %*% X else X, A %*% y)$coefficients[2]
  cat("canal", canal, ": log-vraisemblance", round(o$objective, 2), ", intensite", round(o$maximum, 3), ", pente", round(b, 3), ", effet total", round(if (canal == "y") b / (1 - o$maximum) else b, 3), "\n") }
s <- lm(y ~ w$urbanisation + as.vector(W %*% w$urbanisation)); cat("canal X : log-vraisemblance", round(as.numeric(logLik(s)), 2), "\n"); print(round(coef(summary(s))[2:3, 1:2] |> unname(), 3))
if (requireNamespace("spatialreg", quietly = TRUE)) {
  lw <- spdep::mat2listw(C, style = "W"); m <- spatialreg::lagsarlm(analphabetisme ~ urbanisation, w, lw); e <- spatialreg::errorsarlm(analphabetisme ~ urbanisation, w, lw)
  cat("spatialreg : SAR", round(c(m$LL, m$rho, m$coefficients[2]), 3), "; SEM", round(c(e$LL, e$lambda, e$coefficients[2]), 3), "\n"); i <- spatialreg::impacts(m, listw = lw)
  cat("effets moyens du SAR : direct", round(i$direct, 3), ", indirect", round(i$indirect, 3), ", total", round(i$total, 3), "\n")
} else cat("spatialreg absent : controle non fait\n")
