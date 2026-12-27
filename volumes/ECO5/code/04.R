# ECO5, chapitre 4 : Wald, rapport de vraisemblance, facteurs communs. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO5/code/04.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- nb2listw(mat2listw(C, style = "B")$neighbours, style = "W")
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
d <- data.frame(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a)), urb = w$urbanisation / 10, ana = w$analphabetisme / 10); d$vurb <- drop(W %*% d$urb); d$vana <- drop(W %*% d$ana)
for (q in c("PME", "industrie", "eau")) {
  f <- as.formula(paste(q, "~ urb + ana")); a <- lagsarlm(f, d, l, method = "eigen"); e <- errorsarlm(f, d, l, method = "eigen"); s <- lagsarlm(f, d, l, Durbin = TRUE, method = "eigen"); sa <- summary(a); se <- summary(e)
  cat(sprintf("%-10s SAR : rapport %.2f, Wald %.2f ; SEM : rapport %.2f, Wald %.2f\n", q, sa$LR1$statistic, sa$Wald1$statistic, se$LR1$statistic, se$Wald1$statistic))
  b <- coef(s); V <- s$resvar[-1, -1]; r <- b[1]; u <- b[3:4]; t <- b[5:6]; Z <- matrix(0, 2, 1); D2 <- diag(2)      # ordre : rho, constante, b, theta
  G <- list(t + r * u, t / u + r, u + t / r); J <- list(cbind(u, Z, r * D2, D2), cbind(1, Z, diag(-t / u^2), diag(1 / u)), cbind(-t / r^2, Z, D2, D2 / r))
  w <- mapply(function(g, j) drop(g %*% solve(j %*% V %*% t(j)) %*% g), G, J)
  cat(sprintf("           facteurs communs : rapport %.2f ; Wald, trois ecritures : %s\n", 2 * (as.numeric(logLik(s)) - as.numeric(logLik(e))), paste(sprintf("%.2f", w), collapse = ", ")))
}
