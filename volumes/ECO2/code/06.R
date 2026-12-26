# ECO2, chapitre 6 : normaliser, par ligne ou par le rayon spectral. R de base, puis controle avec spatialreg s'il est installe.
# Depuis la racine du dépôt :  Rscript volumes/ECO2/code/06.R
par_ligne <- function(B) { stopifnot(all(rowSums(B) > 0)); B / rowSums(B) }
rayon <- function(B) max(Mod(eigen(B, only.values = TRUE)$values))
choc <- function(W, rho, x) solve(diag(nrow(W)) - rho * W, x)
moran <- function(W, y) { z <- y - mean(y); length(y) / sum(W) * sum(z * (W %*% z)) / sum(z^2) }
maximum <- function(W, y) {
  om <- eigen(W, only.values = TRUE)$values; n <- length(y); borne <- 1 / range(Re(om)); marge <- 1e-9 * diff(borne)
  L <- function(r) { e <- y - r * W %*% y; e <- e - mean(e); -n / 2 * (log(2 * pi * mean(e^2)) + 1) + sum(Re(log(as.complex(1 - r * om)))) }
  o <- optimize(L, c(borne[1] + marge, borne[2] - marge), maximum = TRUE, tol = 1e-10 * diff(borne)); c(rho = o$maximum, logv = o$objective)
}

cat("1. Quatre villes (exemple invente)\n")
C4 <- matrix(c(0,1,1,0, 1,0,1,0, 1,1,0,1, 0,0,1,0), 4, byrow = TRUE); y4 <- c(10, 20, 30, 40)
cat("rayon :", round(rayon(C4), 4), "\n")
for (W in list(par_ligne(C4), C4 / rayon(C4))) { cat("Wy =", round(W %*% y4, 3), "  choc partout :", round(choc(W, .5, rep(1, 4)), 3), "\n") }

cat("\n2. Les 48 wilayas\n")
p <- read.csv("donnees/algerie/points_48.csv", colClasses = c(code = "character")); y <- read.csv("donnees/algerie/wilayas_2008.csv")$analphabetisme
e <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(e$code_i, p$code), match(e$code_j, p$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1
cat("rayon :", round(rayon(C), 4), "\n")
L <- list("brute" = C, "divisee par 8" = C / 8, "divisee par le rayon" = C / rayon(C), "par ligne" = par_ligne(C))
print(round(t(sapply(L, function(W) c(moran = moran(W, y), maximum(W, y)))), 4))
z <- choc(C / rayon(C), .5, rep(1, 48)); cat("choc partout, de", round(min(z), 2), "a", round(max(z), 2), "; par ligne :", round(range(choc(par_ligne(C), .5, rep(1, 48))), 2), "\n")

if (requireNamespace("spatialreg", quietly = TRUE)) {
  cat("\n3. spatialreg\n"); d <- data.frame(y = y)
  for (s in c("B", "W")) { m <- spatialreg::lagsarlm(y ~ 1, d, spdep::mat2listw(C, style = s), tol.solve = 1e-20); cat(s, ": rho", round(m$rho, 4), " log-vraisemblance", round(as.numeric(logLik(m)), 4), "\n") }
} else cat("spatialreg absent : controle non fait\n")
