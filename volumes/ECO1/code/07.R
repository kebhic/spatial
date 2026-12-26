# ECO1, chapitre 7 : correlation spatiale n'est pas causalite. R de base.
# Depuis la racine du dépôt :  Rscript volumes/ECO1/code/07.R
cat("1. Six communes (exemple invente)\n"); sans <- c(8, 9, 10, 3, 4, 5); aide <- c(1, 1, 1, 0, 0, 0); avant <- c(6, 7, 8, 1, 2, 3); vu <- sans + 2 * aide
cat("ecart observe", coef(lm(vu ~ aide))[2], "; double difference", coef(lm(vu - avant ~ aide))[2], "\n")

cat("\n2. ANSEJ et PME, 48 wilayas\n")
w <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character")); p <- read.csv("donnees/pme/pme_48.csv", colClasses = c(code = "character")); a <- read.csv("donnees/pme/ansej_48.csv", colClasses = c(code = "character"))
n <- function(d, v, t) { q <- d[d$periode == t, ]; q[match(w$code, q$code), v] }; pme <- function(t) n(p, "pme", paste0(t, "-12"))
x <- 1000 * (n(a, "projets", "2013-06") - n(a, "projets", "2011-06")) / w$population; g <- function(s, t) 100 * log(pme(t) / pme(s)) / (t - s); d <- data.frame(x, niveau14 = 1000 * pme(2014) / w$population, niveau03 = 1000 * pme(2003) / w$population, avant = g(2003, 2010), apres = g(2010, 2014)); d$dd <- d$apres - d$avant
for (v in names(d)[-1]) cat(sprintf("%-9s 48 wilayas %6.2f (%.2f)   sans Saida %6.2f (%.2f)\n", v, coef(summary(lm(d[[v]] ~ x)))[2, 1], coef(summary(lm(d[[v]] ~ x)))[2, 2], coef(lm(d[[v]] ~ x, subset = w$code != "20"))[2], coef(summary(lm(d[[v]] ~ x, subset = w$code != "20")))[2, 2]))
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character")); C <- matrix(0, 48, 48); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; d$wx <- as.vector((C / rowSums(C)) %*% x)
for (v in c("avant", "apres", "dd")) cat("projets des voisines,", v, ":", round(coef(summary(lm(d[[v]] ~ x + d$wx)))["d$wx", 1:2], 2), "\n")
