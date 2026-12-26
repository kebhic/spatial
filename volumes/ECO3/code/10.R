# ECO3, chapitre 10 : quatre theories face aux donnees. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO3/code/10.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; l <- mat2listw(C / rowSums(C), style = "W")
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; a <- lire("pme/ansej_48.csv"); a <- a[a$periode == "2015-12", ]; i <- lire("pme/industrie_2014.csv"); e <- tapply(lire("eau/credits_48.csv")$consommation_kda, lire("eau/credits_48.csv")$code, sum)
v <- function(x, k) log(1000 * x[[k]][match(w$code, x$code)] / w$population)
d <- data.frame(pme = v(p, "pme"), ind = v(i, "emploi"), ansej = v(a, "projets"), eau = log(as.numeric(e[w$code]) / w$population), urb = w$urbanisation / 10, anal = w$analphabetisme / 10, lpop = log(w$population))
essais <- function(F, ...) { q <- lapply(list(c(-.5, .5), c(.5, -.5), c(.3, .3)), function(z) suppressWarnings(sacsarlm(F, d, l, control = list(pars = z), ...))); q[[which.max(sapply(q, logLik))]] }
corrige <- function(m) { k <- attr(logLik(m), "df"); AIC(m) + 2 * k * (k + 1) / (48 - k - 1) }
for (F in list(pme ~ urb + anal, ind ~ urb + anal, ansej ~ urb + anal, eau ~ urb + lpop, eau ~ urb + anal)) {
  M <- list(lineaire = lm(F, d), SLX = lmSLX(F, d, l), SAR = lagsarlm(F, d, l), SEM = errorsarlm(F, d, l), SDM = lagsarlm(F, d, l, Durbin = TRUE), SDEM = errorsarlm(F, d, l, Durbin = TRUE), SAC = essais(F), GNS = essais(F, Durbin = TRUE))
  z <- sapply(M, corrige); q <- exp(-(z - min(z)) / 2); q <- 100 * q / sum(q)
  cat(sprintf("%-20s SAR : rho %.2f ; poids : %s\n", deparse(F), M$SAR$rho, paste(names(M), sprintf("%.0f", q), collapse = ", ")))
}
