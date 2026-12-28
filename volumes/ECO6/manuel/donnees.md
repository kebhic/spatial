# Données et sources {#sec-donnees}

Tous les fichiers sont dans le dossier `donnees/` du dépôt <https://github.com/kebhic/spatial>. Leur préparation est écrite dans des programmes, dans le même dossier.

| Fichier | Contenu | Source et licence |
|:---------|:-------|:---------|
| `wilayas_48.geojson` | Limites des 48 wilayas | geoBoundaries [@runfola2020], d'après OpenStreetMap, ODbL 1.0 |
| `contiguite_48.csv` | 117 frontières communes | Calculé sur les limites, ODbL 1.0 |
| `points_48.csv` | Chefs-lieux et centres | GeoNames, CC BY 4.0 ; centres, ODbL 1.0 |
| `routes_48.csv` | Distances à vol d'oiseau entre chefs-lieux (et par la route) | Natural Earth, domaine public ; GeoNames, CC BY 4.0 |
| `wilayas_2008.csv` | Population, urbanisation, analphabétisme | ONS, RGPH 2008 |
| `pme_48.csv` | PME, 2003 à 2022 | Bulletins de la PME, données de la CNAS |
| `industrie_2014.csv` | Production et emploi industriels | Bulletins de la PME |
| `credits_48.csv` | Crédits publics pour l'eau, 2006 à 2017 | Classeurs « Situation des crédits de paiements » ; organisme d'origine à préciser |

: Fichiers utilisés dans ce livre {#tbl-fichiers}

**Limites à connaître.**

- Les limites territoriales ne sont pas officielles. Elles ne conviennent ni à un usage cadastral ni à un usage juridique.
- Les variables explicatives et la population sont celles de 2008, même pour les PME de 2022.
- Les PME sont des sociétés privées (personnes morales) déclarées à la CNAS. Les entrepreneurs individuels n'y figurent pas.
- Dans les bulletins de la PME, certaines années présentent des ruptures ou des incohérences, décrites dans le fichier `LISEZMOI.md`.
- Les crédits d'eau sont en dinars courants. Seuls des totaux sont publiés. Le classeur de 2017 contient presque deux fois moins de lignes que celui de 2016 : il est peut-être incomplet.
- Au chapitre 6, les « copies de la carte » sont des Algéries séparées, avec les mêmes variables et des chocs nouveaux.
- Au chapitre 7, le niveau de fin 2015 baisse sans explication à Tamanrasset et à Naâma dans le bulletin. Ces points sont gardés.
- Au chapitre 8, les surfaces sont mesurées sur un fond de carte simplifié.
- Les pays voisins de l'Algérie ne figurent pas dans les matrices de wilayas.

Les pages <https://kebhic.github.io/spatial/donnees.html>, <https://kebhic.github.io/spatial/atlas-pme.html> et <https://kebhic.github.io/spatial/atlas-eau.html> donnent les fiches complètes.
