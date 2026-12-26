# ECO3, chapitre 8 : le SAC. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO3/code/08.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
w <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character")); i <- read.csv("donnees/pme/industrie_2014.csv", colClasses = c(code = "character"))
p <- read.csv("donnees/pme/pme_48.csv", colClasses = c(code = "character")); p <- p[p$periode == "2022-12", ]
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; l <- mat2listw(C / rowSums(C), style = "W")
d <- data.frame(ind = log(1000 * i$emploi[match(w$code, i$code)] / w$population), pme = log(1000 * p$pme[match(w$code, p$code)] / w$population),
                urb = w$urbanisation / 10, anal = w$analphabetisme / 10)
# La vraisemblance a plusieurs sommets : on part de quatre points et on montre chaque arrivee
departs <- list(c(.5, -.5), c(-.5, .5), c(.3, .3), c(.7, -.9))
for (y in c("pme", "ind")) for (v in list("1", "urb", c("urb", "anal"))) {
  F <- reformulate(v, y); q <- lapply(departs, function(a) suppressWarnings(sacsarlm(F, d, l, control = list(pars = a)))); m <- q[[which.max(sapply(q, logLik))]]
  cat(sprintf("%s ~ %s : rho %.2f, lambda %.2f, AIC %.1f ; arrivees : %s\n", y, paste(v, collapse = " + "), m$rho, m$lambda, AIC(m), paste(sapply(q, function(z) sprintf("(%.2f ; %.2f)", z$rho, z$lambda)), collapse = " ")))
  if (length(v) == 2) { e <- impacts(m, listw = l); cat(sprintf("   anal : direct %.2f, indirect %.2f, total %.2f\n", e$direct[2], e$indirect[2], e$total[2]))
    g <- lapply(departs, function(a) suppressWarnings(sacsarlm(F, d, l, Durbin = TRUE, control = list(pars = a)))); cat(sprintf("   SAC vers GNS : LR %.2f\n", 2 * (max(sapply(g, logLik)) - as.numeric(logLik(m))))) }
}
