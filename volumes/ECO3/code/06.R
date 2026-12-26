# ECO3, chapitre 6 : le SDM. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO3/code/06.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
w <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character")); i <- read.csv("donnees/pme/industrie_2014.csv", colClasses = c(code = "character"))
p <- read.csv("donnees/pme/pme_48.csv", colClasses = c(code = "character")); p <- p[p$periode == "2022-12", ]
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; l <- mat2listw(C / rowSums(C), style = "W")
d <- data.frame(ind = log(1000 * i$emploi[match(w$code, i$code)] / w$population), pme = log(1000 * p$pme[match(w$code, p$code)] / w$population),
                urb = w$urbanisation / 10, anal = w$analphabetisme / 10)
# rho et lambda peuvent se compenser : on part de plusieurs points et on garde le meilleur
essais <- function(F, ...) { q <- lapply(list(c(-.5, .5), c(.5, -.5), c(.3, .3)), function(a) sacsarlm(F, d, l, control = list(pars = a), ...)); q[[which.max(sapply(q, logLik))]] }
for (F in list(pme ~ urb + anal, ind ~ urb + anal)) {
  M <- list(lineaire = lm(F, d), SLX = lmSLX(F, d, l), SAR = lagsarlm(F, d, l), SEM = errorsarlm(F, d, l), SDM = lagsarlm(F, d, l, Durbin = TRUE), SDEM = errorsarlm(F, d, l, Durbin = TRUE), SAC = essais(F), GNS = essais(F, Durbin = TRUE))
  cat("\n", deparse(F), "\n AIC : ", paste(names(M), sprintf("%.1f", sapply(M, AIC)), collapse = " ; "), "\n", sep = " ")
  s <- M$SDM; e <- impacts(s, listw = l); cat(sprintf("  SDM : rho %.2f ; coefficients %s\n", s$rho, paste(sprintf("%.2f", coef(s)[-(1:2)]), collapse = " ")))
  for (k in 1:2) cat(sprintf("  %-5s direct %.2f, indirect %.2f, total %.2f\n", c("urb", "anal")[k], e$direct[k], e$indirect[k], e$total[k]))
  for (n in c("SLX", "SAR", "SEM")) cat(sprintf("  SDM vers %s : LR %.2f\n", n, 2 * (as.numeric(logLik(s)) - as.numeric(logLik(M[[n]])))))
}
