# Étude 00, en R : mêmes données, calcul indépendant avec sf et spdep, comparé au résultat Python.
# Depuis la racine du dépôt :  Rscript etudes/00-chaine/chaine.R      Demande sf, spdep, spatialreg, jsonlite.
suppressPackageStartupMessages({library(sf); library(spdep)})
carte <- st_read("donnees/algerie/wilayas_48.geojson", quiet = TRUE)
tab   <- read.csv("donnees/algerie/wilayas_2008.csv", colClasses = c(code = "character"))
e     <- read.csv("donnees/algerie/contiguite_48.csv", colClasses = c(code_i = "character", code_j = "character"))
carte <- merge(carte, tab[, c("code", "urbanisation", "analphabetisme")], by = "code")
carte <- carte[order(carte$code), ]
plan  <- st_transform(carte, "+proj=laea +lat_0=28 +lon_0=3 +units=m +ellps=WGS84")

# Voisinages recalculés depuis la carte, puis comparés au fichier de contiguïté
nb <- poly2nb(plan, queen = TRUE, snap = 50)
C  <- nb2mat(nb, style = "B"); dimnames(C) <- list(carte$code, carte$code)
F  <- C * 0; F[cbind(e$code_i, e$code_j)] <- 1; F[cbind(e$code_j, e$code_i)] <- 1
stopifnot(all(C == F))
lw <- nb2listw(nb, style = "W")
vp <- spatialreg::eigenw(lw)
r  <- list(liens = sum(C) / 2, rho_min = 1 / min(vp), rho_max = 1 / max(vp))
for (v in c("analphabetisme", "urbanisation")) {
  m <- moran.test(carte[[v]], lw, randomisation = FALSE, alternative = "greater")
  r[[v]] <- list(I = unname(m$estimate[1]), z = unname(m$statistic))
}
S <- spatialreg::invIrW(lw, 0.5)
r$effet_direct_05 <- mean(diag(S)); r$effet_total_05 <- sum(S) / nrow(S)
py <- jsonlite::fromJSON("etudes/00-chaine/resultats_python.json")
ecart <- max(abs(c(r$liens - py$liens, r$rho_min - py$rho_min, r$effet_direct_05 - py$effet_direct_05,
  r$analphabetisme$I - py$analphabetisme$I, r$analphabetisme$z - py$analphabetisme$z,
  r$urbanisation$I - py$urbanisation$I, r$urbanisation$z - py$urbanisation$z)))
r$ecart_maximal_python <- ecart
stopifnot(ecart < 1e-8)
jsonlite::write_json(r, "etudes/00-chaine/resultats_r.json", auto_unbox = TRUE, digits = 12, pretty = TRUE)
cat(jsonlite::toJSON(r, auto_unbox = TRUE, digits = 10, pretty = TRUE), "\n")
