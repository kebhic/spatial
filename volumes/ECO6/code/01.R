# ECO6, chapitre 1 : coefficients et effets des cinq modeles, puis une wilaya qui change seule. Demande spdep et spatialreg.
# Depuis la racine du depot :  Rscript volumes/ECO6/code/01.R
suppressPackageStartupMessages({library(spdep); library(spatialreg)})
lire <- function(f) read.csv(file.path("donnees", f), colClasses = c(code = "character"))
w <- lire("algerie/wilayas_2008.csv"); f <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character")); n <- 48
C <- matrix(0, n, n); ij <- cbind(match(f$code_i, w$code), match(f$code_j, w$code)); C[ij] <- 1; C[ij[, 2:1]] <- 1; W <- C / rowSums(C); l <- mat2listw(W, style = "W")
p <- lire("pme/pme_48.csv"); p <- p[p$periode == "2022-12", ]; i <- lire("pme/industrie_2014.csv"); a <- lire("eau/credits_48.csv"); a <- tapply(a$consommation_kda, a$code, sum)
v <- function(x, k) log(1000 * x[match(w$code, k)] / w$population)
Y <- list(PME = v(p$pme, p$code), industrie = v(i$emploi, i$code), eau = v(a, names(a))); d <- data.frame(urb = w$urbanisation / 10, ana = w$analphabetisme / 10); X <- cbind(1, d$urb, d$ana)
ligne <- function(m, b, r, i) cat(sprintf("  %-11s beta %.2f  force %.2f  direct %.2f  indirect %.2f  total %.2f\n", m, b, r, i[1], i[2], i[3]))
cat("Analphabetisme : le coefficient, puis les effets moyens de spatialreg\n")
for (q in names(Y)) { d$y <- Y[[q]]; cat(" ", q, "\n"); g <- y ~ urb + ana
  b <- coef(lm(g, d))["ana"]; ligne("regression", b, 0, c(b, 0, b))
  s <- lmSLX(g, d, l); b <- coef(s); t <- unname(b["lag.ana"]); ligne("SLX", b["ana"], 0, c(b["ana"], t, b["ana"] + t))
  for (z in c("SAR", "SDM")) { s <- lagsarlm(g, d, l, Durbin = z == "SDM", method = "eigen", tol.solve = 1e-14); e <- impacts(s, listw = l); ligne(z, coef(s)["ana"], s$rho, c(e$direct[2], e$indirect[2], e$total[2])); if (q == "industrie" && z == "SAR") garde <- s }
  s <- errorsarlm(g, d, l, method = "eigen"); b <- coef(s)["ana"]; ligne("SEM", b, s$lambda, c(b, 0, b)) }
V <- solve(diag(n) - garde$rho * W); b <- coef(garde)[c("urb", "ana")]; k <- match("Setif", w$wilaya); e <- -.5 * b["ana"] * V[, k]; o <- order(-e)[2:5]
cat(sprintf("Industrie, SAR, cinq points de moins a Setif : photo %+.1f %%, film %+.1f %% ; %s\n", 100 * (exp(-.5 * b["ana"]) - 1), 100 * (exp(e[k]) - 1), paste(sprintf("%s %+.1f %%", w$wilaya[o], 100 * (exp(e[o]) - 1)), collapse = ", ")))
cat("Pentes attendues dans la regression si ce SAR est vrai :", sprintf("%.2f", solve(crossprod(X), t(X) %*% V %*% X[, -1]) [-1, ] %*% b), "\n")
