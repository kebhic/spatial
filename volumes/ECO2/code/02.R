# ECO2, chapitre 2 : construire W à la main. Tout en R de base, puis contrôle avec spdep s'il est installé.
# Depuis la racine du dépôt :  Rscript volumes/ECO2/code/02.R
options(digits = 5)

contiguite <- function(n, liens) {        # liens : une ligne par paire de voisins
  C <- matrix(0, n, n)
  C[liens] <- 1
  C[liens[, 2:1]] <- 1
  C
}
normaliser <- function(C) {               # R divise colonne par colonne : chaque ligne i est divisée par d[i]
  d <- rowSums(C)
  if (any(d == 0)) stop("un territoire n'a aucun voisin")
  C / d
}

cat("1. Trois wilayas : Tizi Ouzou, Bejaia, Jijel\n")
W3 <- normaliser(contiguite(3, rbind(c(1, 2), c(2, 3))))
y3 <- c(22.0, 24.2, 21.1)
print(W3); cat("Wy =", W3 %*% y3, "\n"); cat("W2 =\n"); print(W3 %*% W3)

cat("\n2. Grille 2 x 2, donnees simulees\n")
y4    <- c(10, 12, 20, 30)
tour  <- rbind(c(1, 2), c(1, 3), c(2, 4), c(3, 4))
reine <- rbind(tour, c(1, 4), c(2, 3))
cat("tour  Wy =", normaliser(contiguite(4, tour)) %*% y4, "\n")
cat("reine Wy =", normaliser(contiguite(4, reine)) %*% y4, "\n")

cat("\n3. Cinq wilayas\n")
noms <- c("Bejaia", "Bouira", "Tizi Ouzou", "Setif", "Bordj Bou Arreridj")
W5 <- normaliser(contiguite(5, rbind(c(1, 2), c(1, 3), c(1, 4), c(1, 5), c(2, 3), c(2, 5), c(4, 5))))
y5 <- c(24.2, 22.4, 22.0, 22.2, 22.7)
print(round(W5, 3)); cat("Wy =", W5 %*% y5, "\n")

cat("\n4. Les 48 wilayas\n")
t <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character"))
e <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- contiguite(48, cbind(match(e$code_i, t$code), match(e$code_j, t$code)))
W <- normaliser(C); Wy <- drop(W %*% t$analphabetisme)
cat("liens :", sum(C) / 2, " sommes des lignes toutes egales a 1 :", all(abs(rowSums(W) - 1) < 1e-12), "\n")
print(data.frame(wilaya = noms, cinq = round(drop(W5 %*% y5), 3),
                 quarante_huit = round(Wy[match(c("06", "10", "15", "19", "34"), t$code)], 3)))
if (requireNamespace("spdep", quietly = TRUE)) {
  lw <- spdep::mat2listw(W, style = "W")
  cat("ecart maximal avec spdep :", format(max(abs(spdep::lag.listw(lw, t$analphabetisme) - Wy)), digits = 1), "\n")
} else cat("spdep absent : controle non fait\n")
