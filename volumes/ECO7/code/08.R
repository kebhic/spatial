# ECO7, chapitre 8 : stabilite. Test de Chow a chaque date, par zone, et echo par fenetres.
# Depuis la racine du depot :  Rscript volumes/ECO7/code/08.R
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); n <- 48
f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1
W <- C / rowSums(C); p <- lire("pme/pme_48.csv"); p <- p[p$periode %in% paste0(2003:2022, "-12"), ]
Y <- log(1000 * sweep(tapply(p$pme, list(p$periode, factor(p$code, levels = w$code)), sum), 2, w$population, "/"))
d <- data.frame(y = c(t(Y[-1, ])), l = c(t(Y[-20, ])), id = factor(rep(1:n, 19)), an = rep(2004:2022, each = n)); d$date <- factor(d$an); d$zone <- factor(w$zone[as.integer(d$id)]); d$nom <- w$wilaya[as.integer(d$id)]
chow <- function(m0, m1, d) { a <- anova(lm(m0, d), lm(m1, d)); a$F[2] * a$Df[2] }

cat("1. Une rupture a chaque date : statistique, puis elan avant et apres\n")
serie <- function(d, separe) sapply(2008:2019, function(a) { d$ap <- factor(d$an >= a); if (separe) chow(y ~ l + id:ap + date, y ~ l:ap + id:ap + date, d) else chow(y ~ l + id + date, y ~ l:ap + id + date, d) })
trois <- d$nom %in% c("Tissemsilt", "Naâma", "Tamanrasset")
cat("   epoques separees      ", sprintf("%.1f", serie(d, TRUE)), "\n"); cat("   sans les trois wilayas", sprintf("%.1f", serie(droplevels(d[!trois, ]), TRUE)), "\n"); cat("   effets communs        ", sprintf("%.1f", serie(d, FALSE)), "\n")
d$ap <- factor(d$an >= 2015); b <- coef(lm(y ~ l:ap + id:ap + date, d)); cat("   elan avant 2015, puis apres", sprintf("%.2f", b[grepl("^l:", names(b))]), "\n")

cat("2. Une pente par zone\n"); d$zd <- interaction(d$zone, d$date)
for (k in c("date", "zd")) { m <- as.formula(paste("y ~ l + id +", k)); m1 <- as.formula(paste("y ~ l:zone + id +", k)); b <- coef(lm(m1, d)); b <- b[grepl("^l:", names(b))]; cat(sprintf("   %-5s", k), paste(sub("l:zone", "", names(b)), sprintf("%.3f", b)), "; statistique", sprintf("%.1f", chow(m, m1, d)), "\n") }

cat("3. Echo par fenetres de 7 ans, avec elan\n"); perp <- function(m) qr.Q(qr(cbind(1, diag(m)[, -1])))[, -1]; Fn <- perp(n); Wt <- t(Fn) %*% W %*% Fn; Ft <- perp(7)
ech <- function(z) { r <- function(q) t(Ft) %*% q %*% Fn; a <- r(z[-1, ]); v <- a %*% t(Wt); b <- r(z[-8, ]); Z <- cbind(c(b), c(b %*% t(Wt))); l <- function(q) 6 * as.numeric(determinant(diag(n - 1) - q * Wt)$modulus) - length(a) / 2 * log(sum(lm.fit(Z, c(a - q * v))$residuals^2)); o <- optimize(l, c(-.9, .95), maximum = TRUE, tol = 1e-8); c(o$maximum, 2 * (o$objective - l(0))) }
E <- sapply(1:13, function(k) ech(Y[k:(k + 7), ])); cat("   rho", sprintf("%.2f", E[1, ]), "\n   LR ", sprintf("%.1f", E[2, ]), "\n")
g <- !(w$wilaya %in% c("Tissemsilt", "Naâma", "Tamanrasset")); n <- sum(g); W <- C[g, g] / rowSums(C[g, g]); Fn <- perp(n); Wt <- t(Fn) %*% W %*% Fn
E <- sapply(1:13, function(k) ech(Y[k:(k + 7), g])); cat("   sans les trois wilayas : rho", sprintf("%.2f", E[1, ]), "\n   LR ", sprintf("%.1f", E[2, ]), "\n")
