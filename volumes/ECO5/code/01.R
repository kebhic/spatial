# ECO5, chapitre 1 : indice de Moran des residus. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO5/code/01.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- nb2listw(mat2listw(C, style = "B")$neighbours, style = "W")
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
d <- data.frame(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a)), urb = w$urbanisation / 10, ana = w$analphabetisme / 10); d$vurb <- drop(W %*% d$urb); d$vana <- drop(W %*% d$ana)
for (q in c("PME", "industrie", "eau")) for (m in c("1", "urb", "urb + ana", "urb + ana + vurb + vana")) { r <- lm(as.formula(paste(q, "~", m)), d); t <- lm.morantest(r, l); x <- lm.morantest.exact(r, l); cat(sprintf("%-10s ~ %-24s indice %5.2f ; attendu %.3f ; z %5.2f ; p normale %.3f, exacte %.3f\n", q, m, t$estimate[1], t$estimate[2], t$statistic, t$p.value, x$p.value)) }
