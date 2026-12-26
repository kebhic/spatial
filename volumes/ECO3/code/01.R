# ECO3, chapitre 1 : la famille des modeles. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO3/code/01.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
w <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character")); i <- read.csv("donnees/pme/industrie_2014.csv", colClasses = c(code = "character")); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- mat2listw(W, style = "W")
d <- data.frame(y = log(1000 * i$emploi[match(w$code, i$code)] / w$population), urb = w$urbanisation / 10, anal = w$analphabetisme / 10); F <- y ~ urb + anal
M <- list(lineaire = lm(F, d), SLX = lmSLX(F, d, l), SAR = lagsarlm(F, d, l), SEM = errorsarlm(F, d, l), SDM = lagsarlm(F, d, l, Durbin = TRUE), SDEM = errorsarlm(F, d, l, Durbin = TRUE))
# rho et lambda peuvent se compenser : on part de plusieurs points et on garde le meilleur
essais <- function(...) { q <- lapply(list(c(-.5, .5), c(.5, -.5), c(.3, .3)), function(p) sacsarlm(F, d, l, control = list(pars = p), ...)); q[[which.max(sapply(q, logLik))]] }
M$SAC <- essais(); M$GNS <- essais(Durbin = TRUE)
nul <- function(v) if (is.null(v)) 0 else as.numeric(v)
cat(sprintf("%-9s %10s %7s %6s %7s\n", "", "log-vrais.", "AIC", "rho", "lambda")); for (n in names(M)) cat(sprintf("%-9s %10.2f %7.1f %6.2f %7.2f\n", n, logLik(M[[n]]), AIC(M[[n]]), nul(M[[n]]$rho), nul(if (n %in% c("SAC", "GNS", "SEM", "SDEM")) M[[n]]$lambda)))
rv <- function(g, p, k) { v <- 2 * (as.numeric(logLik(M[[g]])) - as.numeric(logLik(M[[p]]))); cat(sprintf("%5s -> %-9s LR = %5.2f, p = %.4f\n", g, p, v, pchisq(v, k, lower.tail = FALSE))) }
cat("\n"); rv("SLX", "lineaire", 2); rv("SAR", "lineaire", 1); rv("SEM", "lineaire", 1); rv("SDM", "SLX", 1); rv("SDM", "SAR", 2); rv("SDM", "SEM", 2); rv("SDEM", "SLX", 1); rv("SDEM", "SEM", 2); rv("GNS", "SAC", 2)
