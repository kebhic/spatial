# ECO5, chapitre 6 : tests d heteroscedasticite et facteurs d inflation. Demande spdep.
# Depuis la racine du depot :  Rscript volumes/ECO5/code/06.R
suppressPackageStartupMessages({library(spdep)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- nb2listw(mat2listw(C, style = "B")$neighbours, style = "W")
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
d <- data.frame(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a)), urb = w$urbanisation / 10, ana = w$analphabetisme / 10); d$vurb <- drop(W %*% d$urb); d$vana <- drop(W %*% d$ana)
d$lpop <- log(w$population)
bp <- function(r, z) { e <- residuals(r); g <- e^2 / mean(e^2); a <- lm(g ~ z); k <- ncol(cbind(z)); b <- c(sum((fitted(a) - 1)^2) / 2, length(e) * summary(a)$r.squared); sprintf("BP %.1f (%.3f), Koenker %.1f (%.3f)", b[1], 1 - pchisq(b[1], k), b[2], 1 - pchisq(b[2], k)) }
for (q in c("PME", "industrie", "eau")) { r <- lm(as.formula(paste(q, "~ urb + ana + vurb + vana")), d); cat(sprintf("%-10s population : %s ; carres et produit : %s\n", q, bp(r, d$lpop), bp(r, with(d, { u <- urb - mean(urb); a <- ana - mean(ana); cbind(u, a, u^2, a^2, u * a) })))) 
  V <- vcov(r); s <- sqrt(V["ana", "ana"] + V["vana", "vana"] + 2 * V["ana", "vana"]); cat(sprintf("           chez soi %.2f (%.2f), voisines %.2f (%.2f), total %.2f (%.2f)\n", coef(r)["ana"], sqrt(V["ana", "ana"]), coef(r)["vana"], sqrt(V["vana", "vana"]), coef(r)["ana"] + coef(r)["vana"], s)) }
x <- d[, c("urb", "ana", "vurb", "vana")]; cat("facteurs d inflation :", sprintf("%.1f", diag(solve(cor(x)))), "\n")
