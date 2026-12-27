# ECO5, chapitre 7 : AIC, AICc, BIC et poids. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO5/code/07.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- nb2listw(mat2listw(C, style = "B")$neighbours, style = "W")
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
d <- data.frame(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a)), urb = w$urbanisation / 10, ana = w$analphabetisme / 10); d$vurb <- drop(W %*% d$urb); d$vana <- drop(W %*% d$ana)
for (q in c("PME", "industrie", "eau")) {
  f <- as.formula(paste(q, "~ urb + ana")); m <- list(regression = lm(f, d), SLX = lm(update(f, . ~ . + vurb + vana), d), SAR = lagsarlm(f, d, l, method = "eigen"), SEM = errorsarlm(f, d, l, method = "eigen"), SDM = lagsarlm(f, d, l, Durbin = TRUE, method = "eigen"))
  L <- sapply(m, function(u) as.numeric(logLik(u))); k <- sapply(m, function(u) attr(logLik(u), "df")); n <- nrow(d); p <- function(v) { a <- exp(-(v - min(v)) / 2); a / sum(a) }
  C <- list(AIC = -2 * L + 2 * k, AICc = -2 * L + 2 * k + 2 * k * (k + 1) / (n - k - 1), BIC = -2 * L + k * log(n))
  for (c in names(C)) cat(sprintf("%-10s %-4s : %s\n", q, c, paste(sprintf("%s %.1f (%.2f)", names(m), C[[c]], p(C[[c]])), collapse = ", "))) }
