# ECO2, chapitre 8 : choisir W et mesurer la sensibilite au choix. R de base.
# Depuis la racine du dépôt :  Rscript volumes/ECO2/code/08.R
P <- "donnees/algerie/"; n <- 48
p <- read.csv(paste0(P, "points_48.csv"), colClasses = c(code = "character")); w08 <- read.csv(paste0(P, "wilayas_2008.csv"))
lire <- function(f, col = NULL) { r <- read.csv(paste0(P, f), colClasses = c(code_i = "character", code_j = "character"))
  M <- matrix(0, n, n); ij <- cbind(match(r$code_i, p$code), match(r$code_j, p$code)); x <- if (is.null(col)) 1 else r[[col]]; M[ij] <- x; M[ij[, 2:1]] <- x; M }
C <- lire("contiguite_48.csv"); vol <- lire("routes_48.csv", "km_vol"); route <- lire("routes_48.csv", "km_route"); diag(vol) <- diag(route) <- Inf
proches <- function(D, k) { K <- matrix(0, n, n); for (i in 1:n) K[i, order(D[i, ])[1:k]] <- 1; K }
C2 <- ((C + C %*% C) > 0) * 1; diag(C2) <- 0
B <- c(list("Contiguite" = C, "Contiguite, ordres 1 et 2" = C2), setNames(lapply(c(3, 4, 5, 6, 8, 10), function(k) proches(vol, k)), paste(c(3, 4, 5, 6, 8, 10), "plus proches")),
  list("Seuil de 722 km" = (vol <= 722) * 1, "Distance inverse" = 1 / vol, "Distance inverse, carre" = vol^-2, "Distance inverse, cube" = vol^-3, "4 plus proches, route" = proches(route, 4), "Route inverse, carre" = route^-2))
W <- lapply(B, function(M) M / rowSums(M))
maximum <- function(W, y) { om <- eigen(W, only.values = TRUE)$values; u <- y - mean(y); v <- c(W %*% y); v <- v - mean(v)
  L <- function(r) -n / 2 * (log(2 * pi * mean((u - r * v)^2)) + 1) + sum(Re(log(as.complex(1 - r * om))))
  o <- optimize(L, c(max(1 / min(Re(om)), -2) + 1e-6, 1 / max(Re(om)) - 1e-6), maximum = TRUE, tol = 1e-9); c(rho = o$maximum, logv = o$objective) }
set.seed(8); R <- 4999
for (v in c("analphabetisme", "urbanisation")) {
  y <- w08[[v]]; z <- y - mean(y); Z <- replicate(R, sample(z))
  I <- sapply(W, function(w) sum(z * (w %*% z)) / sum(z^2)); IP <- sapply(W, function(w) colSums(Z * (w %*% Z)) / sum(z^2))
  pv <- (colSums(sweep(IP, 2, I - 1e-12, ">=")) + 1) / (R + 1); petit <- apply(apply(IP, 2, function(x) (R + 1 - rank(x)) / R), 1, min)
  M <- t(sapply(W, maximum, y = y)); cat("\n", v, "\n"); print(round(cbind(moran = I, p = pv, M, effet = 1 / (1 - M[, "rho"])), 3))
  cat("p corrigee du choix :", round((sum(petit <= min(pv)) + 1) / (R + 1), 3), "  fausses decouvertes si l'on garde la plus petite :", round(mean(petit <= .05), 3), "\n")
}
