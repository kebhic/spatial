# ECO2, chapitre 7 : unites isolees, asymetrie, connexite. R de base, puis controle avec spdep et spatialreg s'ils sont installes.
# Depuis la racine du dépôt :  Rscript volumes/ECO2/code/07.R
par_ligne <- function(B) { s <- rowSums(B); B / ifelse(s > 0, s, 1) }
atteint <- function(B) { M <- (B > 0) | diag(nrow(B)) == 1; repeat { P <- (M %*% M) > 0; if (all(P == M)) return(M); M <- P } }
nb_groupes <- function(M) nrow(unique((M & t(M)) * 1))
morceaux <- function(B) nb_groupes(atteint(B + t(B))); forts <- function(B) nb_groupes(atteint(B))
moran <- function(W, y, n = length(y)) { z <- y - mean(y); n / sum(W) * sum(z * (W %*% z)) / sum(z^2) }
maximum <- function(W, y, X) {
  om <- eigen(W, only.values = TRUE)$values; u <- lm.fit(X, y)$residuals; v <- lm.fit(X, c(W %*% y))$residuals
  L <- function(r) -length(y) / 2 * log(sum((u - r * v)^2)) + sum(Re(log(as.complex(1 - r * om))))
  optimize(L, c(max(1 / min(Re(om)), -5) + 1e-9, 1 / max(Re(om)) - 1e-9), maximum = TRUE, tol = 1e-11)$maximum
}

cat("1. Six villes (exemple invente)\n")
B6 <- matrix(0, 6, 6, dimnames = list(LETTERS[1:6], LETTERS[1:6])); for (l in c("AB", "BC", "DE")) { a <- substr(l, 1, 1); b <- substr(l, 2, 2); B6[a, b] <- B6[b, a] <- 1 }
cat("morceaux :", morceaux(B6), "  Wy =", par_ligne(B6) %*% c(10, 20, 30, 40, 60, 50), "\n"); print(round(solve(diag(6) - .5 * par_ligne(B6)), 3))

cat("\n2. Les 48 wilayas\n")
p <- read.csv("donnees/algerie/points_48.csv", colClasses = c(code = "character")); y <- read.csv("donnees/algerie/wilayas_2008.csv")$analphabetisme
lire <- function(f, col = NULL) { r <- read.csv(paste0("donnees/algerie/", f), colClasses = c(code_i = "character", code_j = "character"))
  M <- matrix(0, 48, 48); ij <- cbind(match(r$code_i, p$code), match(r$code_j, p$code)); x <- if (is.null(col)) 1 else r[[col]]; M[ij] <- x; M[ij[, 2:1]] <- x; M }
D <- lire("routes_48.csv", "km_vol"); diag(D) <- Inf; C <- lire("contiguite_48.csv"); A <- lire("liaisons_aeriennes_2014.csv")
proches <- function(k) { K <- matrix(0, 48, 48); for (i in 1:48) K[i, order(D[i, ])[1:k]] <- 1; K }; seuil <- function(s) (D <= s) * 1
L <- list("contiguite" = C, "seuil 100 km" = seuil(100), "seuil 150 km" = seuil(150), "seuil 300 km" = seuil(300), "1 plus proche" = proches(1), "4 plus proches" = proches(4), "avions 2014" = A)
print(t(sapply(L, function(B) c(isolees = sum(rowSums(B + t(B)) == 0), morceaux = morceaux(B), groupes_forts = forts(B)))))

cat("\n3. Les 12 wilayas isolees a 100 km\n")
S <- seuil(100); iso <- rowSums(S) == 0; W0 <- par_ligne(S); un <- matrix(1, 48, 1)
cat("Moran, n = 48 :", round(moran(W0, y), 4), "  n = 36 :", round(moran(W0, y, sum(!iso)), 4), "\n")
R <- S; R[iso, ] <- proches(1)[iso, ]; R <- pmax(R, t(R))
print(round(c(zeros = maximum(W0, y, un), zeros_constante = maximum(W0, y, cbind(1, iso)), retirees = maximum(par_ligne(S[!iso, !iso]), y[!iso], un[!iso, , drop = FALSE]),
  reliees = maximum(par_ligne(R), y, un), quatre_proches = maximum(proches(4) / 4, y, un), contiguite = maximum(par_ligne(C), y, un)), 3))

if (requireNamespace("spatialreg", quietly = TRUE)) {
  cat("\n4. spdep et spatialreg\n"); suppressWarnings({ l <- spdep::mat2listw(S, style = "W", zero.policy = TRUE)
  for (a in c(TRUE, FALSE)) cat("Moran, adjust.n =", a, ":", round(spdep::moran.test(y, l, zero.policy = TRUE, adjust.n = a)$estimate[1], 4), "\n")
  d <- data.frame(y = y, iso = iso * 1)
  cat("rho, lignes de zeros :", round(spatialreg::lagsarlm(y ~ 1, d, l, zero.policy = TRUE, tol.solve = 1e-20)$rho, 3), "  avec constante propre :", round(spatialreg::lagsarlm(y ~ iso, d, l, zero.policy = TRUE, tol.solve = 1e-20)$rho, 3), "\n") })
} else cat("spatialreg absent : controle non fait\n")
