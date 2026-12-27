# ECO5, chapitre 2 : tests du multiplicateur de Lagrange. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO5/code/02.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- nb2listw(mat2listw(C, style = "B")$neighbours, style = "W")
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
d <- data.frame(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a)), urb = w$urbanisation / 10, ana = w$analphabetisme / 10); d$vurb <- drop(W %*% d$urb); d$vana <- drop(W %*% d$ana)
for (q in c("PME", "industrie", "eau")) for (m in c("1", "urb + ana", "urb + ana + vurb + vana")) { r <- lm(as.formula(paste(q, "~", m)), d); t <- lm.RStests(r, l, test = c("RSerr", "RSlag")); if (m != "1") t <- c(lm.RStests(r, l, test = c("RSerr", "RSlag")), lm.RStests(r, l, test = "SARMA")); k <- names(t); cat(sprintf("%-10s ~ %-24s %s\n", q, m, paste(sprintf("%s %5.2f (%.3f)", k, sapply(t, function(u) u$statistic), sapply(t, function(u) u$p.value)), collapse = " ; "))) }
for (q in c("PME", "industrie", "eau")) { r <- lagsarlm(as.formula(paste(q, "~ urb + ana")), d, l, method = "eigen"); cat(sprintf("%-10s SAR : rho %.2f ; LM sur ses erreurs %.2f (%.2f)\n", q, r$rho, r$LMtest, 1 - pchisq(r$LMtest, 1))) }
