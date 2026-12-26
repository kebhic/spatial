# Flux de commerce entre huit pays, 2006, en millions de dollars, d'après le paquet R « gravity » (licence Apache 2.0),
# lui-même tiré des données de Head, Mayer et Ries (2010).   Rscript donnees/commerce/preparer_flux.R CHEMIN/gravity_zeros.rdata
load(commandArgs(TRUE)[1])
pays <- c("DZA", "MAR", "TUN", "LBY", "MRT", "FRA", "ITA", "ESP")
d <- as.data.frame(gravity_zeros); d <- d[d$iso_o %in% pays & d$iso_d %in% pays, ]
d <- d[order(match(d$iso_o, pays), match(d$iso_d, pays)), ]
write.csv(data.frame(origine = d$iso_o, destination = d$iso_d, flux = round(d$flow, 2), km = round(d$distw),
  pib_origine = round(d$gdp_o), pib_destination = round(d$gdp_d)), "donnees/commerce/flux_2006.csv", row.names = FALSE, quote = FALSE)
