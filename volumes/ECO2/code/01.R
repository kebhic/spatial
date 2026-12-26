# ECO2, chapitre 1 : qui est voisin de qui ? En R de base, puis contrôle avec spdep s'il est installé.
# Depuis la racine du dépôt :  Rscript volumes/ECO2/code/01.R

grille <- function(r, c, regle) {         # liste : les voisins de chaque case, numérotées ligne par ligne
  p <- expand.grid(j = seq_len(c), i = seq_len(r))
  lapply(seq_len(nrow(p)), function(k) {
    di <- abs(p$i - p$i[k]); dj <- abs(p$j - p$j[k])
    which(if (regle == "tour") di + dj == 1 else pmax(di, dj) == 1)
  })
}
ordres <- function(v, depart) {           # on avance d'un voisin à la fois
  o <- rep(NA, length(v)); o[depart] <- 0; k <- 0
  repeat {
    suivants <- unique(unlist(v[which(o == k)]))
    suivants <- suivants[is.na(o[suivants])]
    if (length(suivants) == 0) return(o)
    k <- k + 1; o[suivants] <- k
  }
}
par_ordre <- function(v, depart) { o <- ordres(v, depart); tabulate(o[o > 0]) }

cat("1. Grille 3 x 3\n")
for (g in c("tour", "reine")) {
  d <- lengths(grille(3, 3, g))
  cat(g, ": coin", d[1], ", bord", d[2], ", centre", d[5], ", liens", sum(d) / 2, "\n")
}
cat("\n2. Centre d'une grille 7 x 7, cases par ordre\n")
for (g in c("tour", "reine")) cat(g, ":", par_ordre(grille(7, 7, g), 25)[1:3], "\n")

cat("\n3. Les 48 wilayas\n")
t <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character"))
e <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
a <- match(e$code_i, t$code); b <- match(e$code_j, t$code)
v <- lapply(seq_len(48), function(i) sort(c(b[a == i], a[b == i])))
cat("moyenne :", mean(lengths(v)), "\n")
print(table(voisines = lengths(v)))
for (c in c("06", "16", "11")) cat(c, ":", par_ordre(v, match(c, t$code)), "\n")
O <- sapply(seq_len(48), function(i) ordres(v, i))
cat("plus grand ordre :", max(O), "\n")

if (requireNamespace("spdep", quietly = TRUE)) {
  nb <- structure(lapply(v, as.integer), class = "nb", region.id = t$code, sym = TRUE)
  lags <- spdep::nblag(nb, maxlag = 9)
  egal <- all(sapply(1:9, function(k) all(spdep::card(lags[[k]]) == colSums(O == k))))
  cat("memes effectifs que spdep::nblag, ordres 1 a 9 :", egal, "\n")
} else cat("spdep absent : controle non fait\n")
