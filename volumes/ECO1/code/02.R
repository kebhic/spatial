# ECO1, chapitre 2 : dependance et heterogeneite spatiales. R de base, puis controle avec spdep s'il est installe.
# Depuis la racine du dépôt :  Rscript volumes/ECO1/code/02.R
moran <- function(W, e) sum(e * (W %*% e)) / sum(e^2)
cat("1. Six villes, deux regions (exemple invente)\n")
y6 <- c(3, 5, 4, 10, 9, 11); g6 <- rep(c("ouest", "est"), each = 3); W6 <- matrix(0, 6, 6); W6[cbind(1:5, 2:6)] <- W6[cbind(2:6, 1:5)] <- 1; W6 <- W6 / rowSums(W6)
cat("Moran de y :", round(moran(W6, y6 - mean(y6)), 3), "  apres retrait des moyennes :", round(moran(W6, y6 - ave(y6, g6)), 3), "\n")

cat("\n2. Les 48 wilayas\n")
w <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character")); w$zone <- factor(w$zone, c("Nord", "Hauts-Plateaux", "Sud"))
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); y <- w$analphabetisme
print(anova(lm(analphabetisme ~ zone, w))); e <- y - ave(y, w$zone); z <- y - mean(y); set.seed(2); B <- 4999
dans <- replicate(B, { q <- ave(z, w$zone, FUN = function(v) v[sample.int(length(v))]); c(moran(W, q), moran(W, q - ave(q, w$zone))) })
cat("Moran de y :", round(moran(W, z), 3), ", melange dans les zones : moyenne", round(mean(dans[1, ]), 3), ", p =", round((1 + sum(dans[1, ] >= moran(W, z))) / (B + 1), 3), "\n")
cat("Moran apres retrait des zones :", round(moran(W, e), 3), ", p =", round((1 + sum(dans[2, ] >= moran(W, e) - 1e-12)) / (B + 1), 3), "\n")

cat("\n3. Une pente par zone\n")
m0 <- lm(analphabetisme ~ urbanisation, w); m1 <- lm(analphabetisme ~ zone + urbanisation, w); m2 <- lm(analphabetisme ~ zone * urbanisation, w)
for (k in levels(w$zone)) print(round(coef(summary(lm(analphabetisme ~ urbanisation, w[w$zone == k, ])))[2, 1:2], 3)); print(anova(m0, m2)[2, 5:6]); print(anova(m1, m2)[2, 5:6])
v <- residuals(m1)^2; LM <- 48 * summary(lm(v ~ zone, w))$r.squared; cat("variances egales ? LM =", round(LM, 2), ", p =", round(pchisq(LM, 2, lower.tail = FALSE), 2), "\n")
if (requireNamespace("spdep", quietly = TRUE)) { q <- spdep::lm.morantest(m2, spdep::mat2listw(C, style = "W")); cat("spdep, residus du modele par zone : Moran", round(q$estimate[1], 3), ", z =", round(q$statistic, 2), "\n") } else cat("spdep absent : controle non fait\n")
