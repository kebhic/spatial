# ECO3, chapitre 7 : le SDEM. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO3/code/07.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
w <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character")); i <- read.csv("donnees/pme/industrie_2014.csv", colClasses = c(code = "character"))
p <- read.csv("donnees/pme/pme_48.csv", colClasses = c(code = "character")); p <- p[p$periode == "2022-12", ]
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- mat2listw(W, style = "W")
d <- data.frame(ind = log(1000 * i$emploi[match(w$code, i$code)] / w$population), pme = log(1000 * p$pme[match(w$code, p$code)] / w$population),
                urb = w$urbanisation / 10, anal = w$analphabetisme / 10)
d$Wurb <- c(W %*% d$urb); d$Wanal <- c(W %*% d$anal); d$W2urb <- c(W %*% d$Wurb); d$W2anal <- c(W %*% d$Wanal)
for (y in c("pme", "ind")) {
  F <- reformulate(c("urb", "anal"), y); s <- errorsarlm(F, d, l, Durbin = TRUE); m <- lagsarlm(F, d, l, Durbin = TRUE)
  g <- lagsarlm(reformulate(c("urb", "anal", "Wurb", "Wanal", "W2urb", "W2anal"), y), d, l)     # le grand modele, avec le second cercle
  e <- impacts(s); cat("\n", y, sprintf(": SDEM lambda %.2f ; AIC SDEM %.1f, SDM %.1f\n", s$lambda, AIC(s), AIC(m)))
  z <- summary(e)$mat; for (k in 1:2) cat(sprintf("  %-5s direct %.2f, indirect %.2f, total %.2f\n", c("urb", "anal")[k], z[k, 1], z[k, 2], z[k, 3]))
  L <- function(q) as.numeric(logLik(q)); cat(sprintf("  2(SDEM - SDM) = %.2f ; grand modele vers SDM : LR %.2f ; vers SDEM : LR %.2f\n", 2 * (L(s) - L(m)), 2 * (L(g) - L(m)), 2 * (L(g) - L(s))))
}
