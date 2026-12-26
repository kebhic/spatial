# ECO1, chapitre 5 : ce que la dependance fait aux moindres carres. R de base, puis controle avec spatialreg s'il est installe.
# Depuis la racine du dépôt :  Rscript volumes/ECO1/code/05.R
cat("1. Six villes autour d'un lac (exemple invente)\n"); W6 <- matrix(0, 6, 6); for (i in 1:6) W6[i, c(i %% 6 + 1, (i - 2) %% 6 + 1)] <- .5
for (x in list(c(1, 1, 1, -1, -1, -1), c(1, -1, 1, -1, 1, -1))) { y <- 10 + 2 * x + 3 * W6 %*% x; cat("x =", x, " pente ordinaire =", coef(lm(y ~ x))[2], "\n") }

cat("\n2. Croissance des PME, 48 wilayas\n")
w <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character")); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character")); p <- read.csv("donnees/pme/pme_48.csv", colClasses = c(code = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C)
a <- p$pme[p$periode == "2003-12"]; b <- p$pme[p$periode == "2022-12"]; w$croissance <- 100 * log(b / a) / 19; w$densite <- log(1000 * a / w$population)
m1 <- lm(croissance ~ densite, w); m2 <- lm(croissance ~ densite + analphabetisme, w); print(round(coef(summary(m1))[2, 1:3], 3)); print(round(coef(summary(m2))[2:3, 1:3], 3))
v <- read.csv("donnees/algerie/points_48.csv"); r <- pi / 180; km <- matrix(6371 * acos(pmin(1, outer(sin(v$lat_ville * r), sin(v$lat_ville * r)) + outer(cos(v$lat_ville * r), cos(v$lat_ville * r)) * cos(outer(v$lon_ville * r, v$lon_ville * r, "-")))), 48); diag(km) <- 0
X <- model.matrix(m2); e <- resid(m2); A <- solve(crossprod(X)); cat("ecarts-types de Conley, 300 km :", round(sqrt(diag(A %*% t(X) %*% (outer(e, e) * pmax(0, 1 - km / 300)) %*% X %*% A))[2:3], 3), "\n")
if (requireNamespace("spatialreg", quietly = TRUE)) { s <- summary(spatialreg::errorsarlm(croissance ~ densite + analphabetisme, w, spdep::mat2listw(C, style = "W"))); cat("spatialreg, erreurs spatiales : lambda", round(s$lambda, 3), "\n"); print(round(s$Coef[2:3, 1:3], 3)) } else cat("spatialreg absent : controle non fait\n")
