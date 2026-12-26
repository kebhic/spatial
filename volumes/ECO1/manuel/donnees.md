# Données et sources {#sec-donnees}

Tous les fichiers sont dans le dossier `donnees/` du dépôt <https://github.com/kebhic/spatial>. Leur préparation est écrite dans des programmes, dans le même dossier.

| Fichier | Contenu | Source et licence |
|:---------|:-------|:---------|
| `wilayas_48.geojson` | Limites des 48 wilayas | geoBoundaries [@runfola2020], d'après OpenStreetMap, ODbL 1.0 |
| `contiguite_48.csv` | 117 frontières communes | Calculé sur les limites, ODbL 1.0 |
| `points_48.csv` | Chefs-lieux et centres | GeoNames, CC BY 4.0 ; centres, ODbL 1.0 |
| `wilayas_2008.csv` | Population, urbanisation, analphabétisme | ONS, RGPH 2008 |
| `pme_48.csv` | PME, créations, radiations, 2003 à 2022 | Bulletins de la PME, données de la CNAS |
| `ansej_48.csv` | Projets financés, cumul, 2007 à 2015 | Bulletins de la PME, données de l'ANSEJ |
| `industrie_2014.csv` | Production et emploi industriels | Bulletins de la PME |

: Fichiers utilisés dans ce livre {#tbl-fichiers}

**Limites à connaître.**

- Les limites territoriales ne sont pas officielles. Elles ne conviennent ni à un usage cadastral ni à un usage juridique.
- La population est celle de 2008, même pour les densités de 2022.
- Les PME sont des sociétés privées (personnes morales) déclarées à la CNAS. Les entrepreneurs individuels n'y figurent pas.
- Les données de PME ont été extraites des bulletins du ministère chargé de l'industrie. Le bulletin du second semestre 2018 manque. En 2015, 2016, 2020 et 2022, certaines valeurs présentent des ruptures ou des incohérences, décrites dans le fichier `LISEZMOI.md`.
- Onze variations brusques du nombre de PME n'ont pas d'explication dans les bulletins. Elles peuvent venir de mises à jour administratives.
- Les pays voisins de l'Algérie ne figurent pas dans les matrices de wilayas.

Les pages <https://kebhic.github.io/spatial/donnees.html> et <https://kebhic.github.io/spatial/atlas-pme.html> donnent les fiches complètes.
