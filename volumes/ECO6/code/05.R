# ECO6, chapitre 5 : les marges des effets, avec spatialreg. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO6/code/05.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); n <- 48
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1
W <- C / rowSums(C); l <- mat2listw(W, style = "W"); ev <- eigenw(l)
i <- lire("pme/industrie_2014.csv")
d <- data.frame(urb = w$urbanisation / 10, ana = w$analphabetisme / 10, y = log(1000 * i$emploi[match(w$code, i$code)] / w$population))
m <- lagsarlm(y ~ urb + ana, d, l, method = "eigen", tol.solve = 1e-14); set.seed(605)

cat("1. Industrie, SAR, analphabetisme : les tirages de impacts()\n")
e <- impacts(m, evalues = ev, R = 100000)
for (k in c("direct", "indirect", "total")) { q <- quantile(e$sres[[k]][, 2], c(.025, .975)); cat(sprintf("   %-8s %.3f  de %.1f a %.1f\n", k, e$res[[k]][2], q[1], q[2])) }

cat("2. La droite (methode delta), a la main\n")
b <- c(coef(m)["ana"], r = unname(m$rho)); K <- m$resvar[c("ana", "rho"), c("ana", "rho")]; v <- function(r) mean(1 / (1 - r * Re(ev)))
g <- list(direct = function(b) b[1] * v(b[2]), indirect = function(b) b[1] * (1 / (1 - b[2]) - v(b[2])), total = function(b) b[1] / (1 - b[2]))
for (k in names(g)) { h <- 1e-5; G <- c(g[[k]](b + c(h, 0)) - g[[k]](b - c(h, 0)), g[[k]](b + c(0, h)) - g[[k]](b - c(0, h))) / 2 / h; s <- sqrt(drop(G %*% K %*% G)); cat(sprintf("   %-8s ecart-type %.2f  z %.2f  de %.2f a %.2f\n", k, s, g[[k]](b) / s, g[[k]](b) - 1.96 * s, g[[k]](b) + 1.96 * s)) }

cat("3. Le recul : rapport de vraisemblance pour beta = 0, puis pour rho = 0\n")
cat(sprintf("   beta = 0 : %.2f ; rho = 0 : %.2f ; seuil 3.84\n", 2 * (logLik(m) - logLik(lagsarlm(y ~ urb, d, l, method = "eigen", tol.solve = 1e-14))), 2 * (logLik(m) - logLik(lm(y ~ urb + ana, d)))))
