# ECO6, chapitre 4 : resumer les effets, avec spatialreg. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO6/code/04.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); n <- 48
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1
W <- C / rowSums(C); l <- mat2listw(W, style = "W"); I <- diag(n)
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv")
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
d <- data.frame(urb = w$urbanisation / 10, ana = w$analphabetisme / 10, ind = v(i$emploi, i$code), pme = v(p$pme, p$code))

cat("1. Industrie, SAR : les trois nombres de impacts()\n")
m <- lagsarlm(ind ~ urb + ana, d, l, method = "eigen", tol.solve = 1e-14); e <- impacts(m, listw = l)
cat(sprintf("   direct %.3f  indirect %.3f  total %.3f\n", e$direct[2], e$indirect[2], e$total[2]))
S <- coef(m)["ana"] * solve(I - m$rho * W); recu <- rowSums(S) - diag(S); envoi <- colSums(S) - diag(S)
cat(sprintf("   recu : de %.3f a %.3f ; envoye : de %.3f a %.3f ; moyennes %.3f et %.3f\n", max(recu), min(recu), max(envoi), min(envoi), mean(recu), mean(envoi)))

cat("2. PME, SDM : deux signes dans l'indirect\n")
m2 <- lagsarlm(pme ~ urb + ana, d, l, Durbin = TRUE, method = "eigen", tol.solve = 1e-14); b <- coef(m2)
P <- solve(I - m2$rho * W, b["ana"] * I + b["lag.ana"] * W); z <- P[row(P) != col(P)]
cat(sprintf("   impacts() : %.3f ; negatifs %.3f (%d) ; positifs %+.3f (%d)\n", impacts(m2, listw = l)$indirect[2], sum(z[z < 0]) / n, sum(z < 0), sum(z[z > 0]) / n, sum(z > 0)))

cat("3. Un point d'analphabetisme en moins dans une wilaya : % de l'emploi industriel du pays\n")
q <- i$emploi[match(w$code, i$code)]; nat <- -10 * colSums(q / sum(q) * S); o <- order(-nat)[1:4]
cat("  ", paste(w$wilaya[o], sprintf("%.2f", nat[o]), collapse = ", "), "\n")
