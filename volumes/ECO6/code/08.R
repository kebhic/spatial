# ECO6, chapitre 8 : la loupe d'une carte, avec spatialreg et classInt.
# Depuis la racine du depot :  Rscript volumes/ECO6/code/08.R
suppressPackageStartupMessages({library(spdep); library(spatialreg); library(classInt)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); n <- 48
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1
W <- C / rowSums(C); l <- mat2listw(W, style = "W"); i <- lire("pme/industrie_2014.csv")
d <- data.frame(urb = w$urbanisation / 10, ana = w$analphabetisme / 10, y = log(1000 * i$emploi[match(w$code, i$code)] / w$population))
m <- lagsarlm(y ~ urb + ana, d, l, method = "eigen", tol.solve = 1e-14); S <- -10 * coef(m)["ana"] * solve(diag(n) - m$rho * W)
L <- list(garde = diag(S), recoit = rowSums(S) - diag(S), envoie = colSums(S) - diag(S), Djelfa = S[, match("Djelfa", w$wilaya)])

cat("1. La loupe d'une carte en quantiles : 1 divise par l'ecart relatif\n")
for (k in names(L)) { v <- L[[k]]; cat(sprintf("   %-7s de %.2f a %.2f ; ecart %.0f %% ; loupe %.1f\n", k, min(v), max(v), 100 * (1 - min(v) / max(v)), 1 / (1 - min(v) / max(v)))) }
cat("2. Quatre decoupages de ce que chaque wilaya envoie : effectifs\n")
v <- L$envoie; b <- list(quantiles = NULL, egales = classIntervals(v, 5, "equal")$brks, naturelles = classIntervals(v, 5, "fisher")$brks, "depuis zero" = seq(0, max(v), length.out = 6))
for (k in names(b)) { c1 <- if (is.null(b[[k]])) floor((rank(v) - 1) * 5 / n) + 1 else findInterval(v, b[[k]], rightmost.closed = TRUE); cat(sprintf("   %-12s %s\n", k, paste(tabulate(c1, 5), collapse = " "))) }
