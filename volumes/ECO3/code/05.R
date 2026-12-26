# ECO3, chapitre 5 : le SMA. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO3/code/05.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
w <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character")); i <- read.csv("donnees/pme/industrie_2014.csv", colClasses = c(code = "character"))
p <- read.csv("donnees/pme/pme_48.csv", colClasses = c(code = "character")); p <- p[p$periode == "2022-12", ]
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1
W <- C / rowSums(C); l <- mat2listw(W, style = "W"); I <- diag(48)
d <- data.frame(ind = log(1000 * i$emploi[match(w$code, i$code)] / w$population), pme = log(1000 * p$pme[match(w$code, p$code)] / w$population),
                urb = w$urbanisation / 10, anal = w$analphabetisme / 10)
# Vraisemblance restreinte, ecrite directement avec la matrice de variance S
restreinte <- function(a, y, X, m) {
  V <- if (m == "SMA") I + a * W else solve(I - a * W); S <- V %*% t(V); K <- solve(S); M <- t(X) %*% K %*% X
  e <- y - X %*% solve(M, t(X) %*% K %*% y); n <- 48 - ncol(X)
  c(-.5 * determinant(S)$modulus - .5 * determinant(M)$modulus - n / 2 * log(sum(e * (K %*% e)) / n))
}
for (F in list(ind ~ urb + anal, pme ~ urb, pme ~ urb + anal)) {
  o <- lm(F, d); X <- model.matrix(o); y <- model.response(model.frame(o)); cat("\n", deparse(F), "\n")
  r <- lapply(c("SMA", "SEM"), function(m) optimize(restreinte, c(-.98, .98), y, X, m, maximum = TRUE))
  a <- spautolm(F, d, l, family = "SMA"); s <- errorsarlm(F, d, l)
  cat(sprintf("  LM %.2f ; lambda SMA %.2f, SEM %.2f ; 2(SEM - SMA) = %.2f\n", lm.RStests(o, l, test = "RSerr")$RSerr$statistic, r[[1]]$maximum, r[[2]]$maximum, 2 * (r[[2]]$objective - r[[1]]$objective)))
  cat(sprintf("  vraisemblance ordinaire, spatialreg : lambda SMA %.2f, SEM %.2f ; 2(SEM - SMA) = %.2f\n", a$lambda, s$lambda, 2 * as.numeric(logLik(s) - logLik(a))))
}
