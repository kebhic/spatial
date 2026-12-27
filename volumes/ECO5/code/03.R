# ECO5, chapitre 3 : versions robustes des tests du multiplicateur de Lagrange. Demande spdep.
# Depuis la racine du depot :  Rscript volumes/ECO5/code/03.R
suppressPackageStartupMessages({library(spdep)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- nb2listw(mat2listw(C, style = "B")$neighbours, style = "W")
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
d <- data.frame(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a)), urb = w$urbanisation / 10, ana = w$analphabetisme / 10); d$vurb <- drop(W %*% d$urb); d$vana <- drop(W %*% d$ana)
for (q in c("PME", "industrie", "eau")) for (m in c("urb + ana", "urb + ana + vurb + vana")) { r <- lm(as.formula(paste(q, "~", m)), d); t <- lm.RStests(r, l, test = c("RSerr", "RSlag", "adjRSerr", "adjRSlag")); cat(sprintf("%-10s ~ %-24s %s\n", q, m, paste(sprintf("%s %5.2f (%.3f)", names(t), sapply(t, function(u) u$statistic), sapply(t, function(u) u$p.value)), collapse = " ; "))) }
# Le test robuste de l'influence est aussi un simple test t : on ajoute la moyenne des valeurs prevues voisines
for (q in c("PME", "industrie", "eau")) { r <- lm(as.formula(paste(q, "~ urb + ana")), d); d$vp <- drop(W %*% fitted(r)); a <- summary(update(r, . ~ . + vp))$coefficients["vp", ]; cat(sprintf("%-10s t = %.2f, p = %.3f\n", q, a[3], a[4])) }
