# ECO3, chapitre 4 : le SEM. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO3/code/04.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
B <- diag(3) - .5 * matrix(c(0, .5, 0, 1, 0, 1, 0, .5, 0), 3); cat("1. Choc de 3 en A :", solve(B, c(3, 0, 0)), "; variances :", round(diag(solve(B) %*% t(solve(B))), 3), "\n")
w <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character")); i <- read.csv("donnees/pme/industrie_2014.csv", colClasses = c(code = "character")); p <- read.csv("donnees/pme/pme_48.csv", colClasses = c(code = "character")); p <- p[p$periode == "2022-12", ]; f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- mat2listw(W, style = "W")
d <- data.frame(ind = log(1000 * i$emploi[match(w$code, i$code)] / w$population), pme = log(1000 * p$pme[match(w$code, p$code)] / w$population), urb = w$urbanisation / 10, anal = w$analphabetisme / 10)
# Hausman.test (spatialreg 1.4.3) oublie une transposee quand W n'est pas symetrique : on refait le calcul.
for (F in list(ind ~ urb + anal, pme ~ urb, pme ~ urb + anal)) {
  o <- lm(F, d); s <- errorsarlm(F, d, l); g <- lagsarlm(F, d, l, Durbin = TRUE); k <- length(coef(o)) - 1; X <- model.matrix(o); A <- solve(diag(48) - s$lambda * W); G <- solve(crossprod(X), t(X)); D <- s$s2 * (G %*% A %*% t(A) %*% t(G) - solve(crossprod(X - s$lambda * W %*% X))); e <- (coef(o) - coef(s)[-1]); H <- c(t(e[-1]) %*% solve(D[-1, -1]) %*% e[-1]); Hc <- c(t(e) %*% solve(D) %*% e); v <- 2 * as.numeric(logLik(g) - logLik(s)); cat("\n", deparse(F), "\n")
  cat(sprintf("  lambda %.2f ; AIC %.1f, %.1f, %.1f ; pentes MCO %s ; SEM %s\n", s$lambda, AIC(o), AIC(s), AIC(g), paste(round(coef(o)[-1], 3), collapse = " "), paste(round(coef(s)[-(1:2)], 3), collapse = " ")))
  cat(sprintf("  lambda = 0 ? LR %.2f, p = %.3f ; Hausman, pentes %.2f, p = %.3f ; avec la constante %.2f ; Hausman.test de spatialreg %.2f ; facteur commun %.2f, p = %.3f\n", 2 * as.numeric(logLik(s) - logLik(o)), pchisq(2 * as.numeric(logLik(s) - logLik(o)), 1, lower.tail = FALSE), H, pchisq(H, k, lower.tail = FALSE), Hc, Hausman.test(s)$statistic, v, pchisq(v, k, lower.tail = FALSE)))
}
