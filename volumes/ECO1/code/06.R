# ECO1, chapitre 6 : identifier un effet de voisinage. R de base.
# Depuis la racine du dépôt :  Rscript volumes/ECO1/code/06.R
cat("1. Trois villes : effet de x en A (exemple invente)\n"); route <- rbind(c(0, 1, 0), c(.5, 0, .5), c(0, 1, 0)); groupe <- matrix(1 / 3, 3, 3)
effet <- function(W, b, t, r) solve(diag(3) - r * W, b * diag(3) + t * W)[, 1]
for (k in list(c(3, .5), c(12, 0), c(7.5, .25))) cat("theta =", k[1], ", rho =", k[2], ": groupe", round(effet(groupe, 6, k[1], k[2]), 2), "; route", round(effet(route, 6, k[1], k[2]), 2), "\n")

cat("\n2. Le panel des PME\n")
p <- read.csv("donnees/pme/pme_48.csv", colClasses = c(code = "character")); p <- p[grepl("-12$", p$periode), ]; p$an <- as.integer(substr(p$periode, 1, 4)); codes <- sort(unique(p$code))
L <- log(tapply(p$pme, list(p$an, p$code), sum)); g <- 100 * diff(L)
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character")); C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, codes), match(f$code_j, codes)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); v <- g %*% t(W)
d <- data.frame(y = as.vector(g[2:19, ]), passe = as.vector(v[1:18, ]), futur = as.vector(rbind(v[3:19, ], NA)), an = factor(rep(2005:2022, 48)), w = factor(rep(codes, each = 18)))
for (m in list(y ~ passe, y ~ passe + an, y ~ passe + an + w)) cat("passe :", round(coef(lm(m, d))["passe"], 3), "\n")
for (m in list(y ~ passe + futur, y ~ passe + futur + an, y ~ passe + futur + an + w)) cat("passe et futur :", round(coef(lm(m, d))[c("passe", "futur")], 3), "\n")
set.seed(6); faux <- replicate(499, { q <- sample(48); d$x <- as.vector(g[1:18, ] %*% t(W[q, q])); coef(lm(y ~ x + an + w, d))["x"] }); cat("fausses voisines, effets d'annee et de wilaya : p =", round((1 + sum(faux >= coef(lm(y ~ passe + an + w, d))["passe"])) / 500, 3), "\n")
memes <- data.frame(y = as.vector(g), v = as.vector(v), an = factor(rep(2004:2022, 48)), w = factor(rep(codes, each = 19))); cat("meme annee, effets d'annee et de wilaya :", round(coef(lm(y ~ v + an + w, memes))["v"], 3), "\n")
