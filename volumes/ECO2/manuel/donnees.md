# Données et sources {#sec-donnees}

Tous les fichiers sont dans le dossier `donnees/` du dépôt <https://github.com/kebhic/spatial>. Leur préparation est écrite dans des programmes, dans le même dossier.

| Fichier | Contenu | Source et licence |
|:---------|:-------|:---------|
| `wilayas_48.geojson` | Limites des 48 wilayas | geoBoundaries [@runfola2020], d'après OpenStreetMap, ODbL 1.0 |
| `contiguite_48.csv` | 117 frontières communes | Calculé sur les limites, ODbL 1.0 |
| `points_48.csv` | Chefs-lieux et centres | GeoNames, CC BY 4.0 ; centres, ODbL 1.0 |
| `wilayas_2008.csv` | Population, urbanisation, analphabétisme | ONS, RGPH 2008 |
| `routes_48.csv` | Distances par la route | Natural Earth, domaine public ; GeoNames, CC BY 4.0 |
| `liaisons_aeriennes_2014.csv` | 37 liaisons entre wilayas | OpenFlights, juin 2014, ODbL 1.0 |
| `flux_2006.csv` | Commerce entre huit pays | @head2010, paquet R `gravity`, Apache 2.0 |

: Fichiers utilisés dans ce livre {#tbl-fichiers}

**Limites à connaître.**

- Les limites territoriales ne sont pas officielles. Elles ne conviennent ni à un usage cadastral ni à un usage juridique.
- Le réseau routier ne contient que les grands axes, au tracé simplifié. Sept coupures ont été raccordées. Sur 28 trajets comparés à la table du Logistics Cluster, l'écart médian est de −5 %.
- Les liaisons aériennes sont anciennes et incomplètes.
- Les pays voisins de l'Algérie ne figurent pas dans les matrices de wilayas.

La page <https://kebhic.github.io/spatial/donnees.html> donne la fiche complète de chaque fichier.
