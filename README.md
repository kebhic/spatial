# SPATIAL

Bibliothèque de sciences spatiales et d'économétrie spatiale, de la licence à la recherche.
Hicham Kebieche, Université Abderrahmane Mira de Béjaïa.

**État, 28 décembre 2026.** Un atlas des PME par wilaya, de 2003 à 2022, est en ligne avec ses données (`donnees/pme`), ainsi qu'un atlas des crédits publics pour l'eau, de 2006 à 2017 (`donnees/eau`). L'architecture, le registre, le site, les premières données et les huit chapitres de chacun des volumes ECO1 et ECO2 existent, ainsi que leurs manuels (`telechargements/ECO1.pdf` et `ECO2.pdf`). Le volume ECO3 existe aussi, avec ses dix chapitres et son manuel (`telechargements/ECO3.pdf`). Le volume ECO4 existe aussi, avec ses neuf chapitres et son manuel (`telechargements/ECO4.pdf`). Le volume ECO5 existe aussi, avec ses huit chapitres et son manuel (`telechargements/ECO5.pdf`). Le volume ECO6 existe aussi, avec ses huit chapitres et son manuel (`telechargements/ECO6.pdf`). Le volume ECO7 commence, avec ses quatre premiers chapitres. Tous attendent une relecture.

## Construire

Il faut [Quarto](https://quarto.org) 1.9 ou plus récent et Python 3.11 ou plus récent, sans module à installer. Le PDF demande LuaLaTeX.

| Pour | Commande |
|:--|:--|
| contrôler le registre | `python outils/registre.py` |
| après avoir ajouté un chapitre au registre | `python outils/generer.py`, puis `quarto render` |
| construire le site et le PDF | `quarto render` |
| construire le site seul | `quarto render --to html` |
| compiler un diaporama | `python outils/diaporama.py ECO2 2` |
| assembler le manuel d'un volume | `python outils/manuel.py ECO2` |
| recalculer les nombres d'un chapitre | `python volumes/ECO2/code/01-exercices.py`, puis `02` à `08` ; de même dans `volumes/ECO1/code/` (`01` à `08`) et `volumes/ECO3/code/` (`01` à `10`), puis `volumes/ECO4/code/` (`01` à `09` ; les `03` et `05` à `09` demandent aussi scipy) et `volumes/ECO5/code/` (`01` à `08` ; le `06` demande aussi scipy), `volumes/ECO6/code/` (`01` à `08`), et enfin `volumes/ECO7/code/` (`01` à `04`) |
| contrôler les liens | `python outils/verifier.py` |
| publier sur `gh-pages` | `python outils/publier.py "message"` |

Refaire les données, les figures ou l'étude 00 demande aussi des modules :

| Pour | Commande | Modules |
|:--|:--|:--|
| limites et contiguïté | `python donnees/algerie/preparer.py FICHIER.geojson` | geopandas, libpysal |
| chefs-lieux et centres | `python donnees/algerie/preparer_points.py cities.json` | geopandas |
| carte de l'accueil | `python outils/carte.py land.geojson` | geopandas, topojson |
| étude 00 | `python etudes/00-chaine/chaine.py`, puis `Rscript etudes/00-chaine/chaine.R` | numpy, pandas, libpysal, esda ; sf, spdep, spatialreg, jsonlite |
| figures | `python outils/figures.py` | aucun ; `rsvg-convert` pour les versions PDF |

## Où modifier quoi

| Fichier | Contenu |
|:--|:--|
| `registre/volumes.toml` | volumes : niveau, vague, prérequis, chapitres, état |
| `registre/bibliotheques.toml` | les douze bibliothèques |
| `registre/externes.toml` | volumes des autres sites servant de prérequis |
| `bibliographie/references.bib` | références contrôlées |
| `theme/site.css` | couleurs, dont les contrastes sont mesurés à chaque construction |

Un cycle dans les prérequis, un volume prévu avant ses prérequis ou un contraste trop faible arrête la construction. `_gen/`, `_variables.yml` et `_site/` sont fabriqués : ne pas les modifier. Les deux premiers restent dans le dépôt, car Quarto les lit dès le départ.

## Licences

Voir [LICENSE.md](LICENSE.md).
