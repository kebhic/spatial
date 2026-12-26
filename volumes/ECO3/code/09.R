# ECO3, chapitre 9 : le GNS et sa famille. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO3/code/09.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
w <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character")); i <- read.csv("donnees/pme/industrie_2014.csv", colClasses = c(code = "character"))
p <- read.csv("donnees/pme/pme_48.csv", colClasses = c(code = "character")); p <- p[p$periode == "2022-12", ]
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; l <- mat2listw(C / rowSums(C), style = "W")
d <- data.frame(ind = log(1000 * i$emploi[match(w$code, i$code)] / w$population), pme = log(1000 * p$pme[match(w$code, p$code)] / w$population),
                urb = w$urbanisation / 10, anal = w$analphabetisme / 10)
essais <- function(F, ...) { q <- lapply(list(c(-.5, .5), c(.5, -.5), c(.3, .3)), function(a) suppressWarnings(sacsarlm(F, d, l, control = list(pars = a), ...))); q[[which.max(sapply(q, logLik))]] }
corrige <- function(m) { k <- attr(logLik(m), "df"); AIC(m) + 2 * k * (k + 1) / (48 - k - 1) }
for (F in list(pme ~ urb + anal, ind ~ urb + anal)) {
  M <- list(lineaire = lm(F, d), SLX = lmSLX(F, d, l), SAR = lagsarlm(F, d, l), SEM = errorsarlm(F, d, l), SDM = lagsarlm(F, d, l, Durbin = TRUE), SDEM = errorsarlm(F, d, l, Durbin = TRUE), SAC = essais(F), GNS = essais(F, Durbin = TRUE))
  a <- sapply(M, corrige); q <- exp(-(a - min(a)) / 2); q <- q / sum(q); cat("\n", deparse(F), "\n")
  for (n in names(M)) cat(sprintf("  %-9s AIC %.1f, corrige %.1f, poids %2.0f %%\n", n, AIC(M[[n]]), a[n], 100 * q[n]))
  g <- M$GNS; e <- impacts(g, listw = l); cat(sprintf("  GNS : rho %.2f, lambda %.2f ; anal : direct %.2f, indirect %.2f, total %.2f\n", g$rho, g$lambda, e$direct[2], e$indirect[2], e$total[2]))
}
