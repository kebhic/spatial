# PME, micro-entreprises et industrie par wilaya

Source : bulletins d'information statistique de la PME, ministère chargé de l'industrie (Algérie), de 2003 à 2022. Données d'origine : CNAS pour les PME, ANSEJ, CNAC et ANGEM pour les dispositifs d'aide.
Les bulletins eux-mêmes ne sont pas reproduits ici. Statistiques publiques : citer le bulletin et l'organisme d'origine.

- `pme_48.csv` : PME privées, personnes morales, 48 wilayas, 39 dates (fin juin et fin décembre). `creations`, `radiations` et `reactivations` sont cumulées depuis le 1er janvier de l'année. `qualite` : voir plus bas.
- `industrie_2014.csv` : production, valeur ajoutée et investissement en millions de dinars, emploi.
- `ansej_48.csv` : projets financés, investissement en milliers de dinars, emplois. Cumul depuis la création du dispositif. 11 dates.
- `cnac_48.csv` : projets et emplois, cumul, 2 dates.
- `angem_48.csv` : microcrédits octroyés, cumul, par secteur pour 2013 et 2014, total seul pour 2019.

Colonne `qualite` de `pme_48.csv`
- `rupture` (fin 2015) : par rapport à juin, le niveau baisse à Tamanrasset (2 913 puis 2 553) et à Naâma (2 885 puis 2 493), et il monte de 25 % à Tissemsilt (2 411 puis 3 006), sans explication dans le bulletin. Partout ailleurs, il monte de 1 à 5 %. Les valeurs de Tissemsilt et de Naâma pourraient être échangées ; ce n'est qu'une hypothèse, et les nombres sont reproduits tels quels. Voir le chapitre 8 d'ECO7.
- `provisoire` (juin 2016) : le total dépasse celui de fin 2016, révisé ensuite.
- `recalcule` (fin 2016 et fin 2018) : valeur d'ouverture du bulletin suivant.
- `incoherent` (juin 2022) : créations du semestre supérieures à celles de l'année entière dans 14 wilayas. À ne pas utiliser.
- Fin 2020, colonne laissée vide : le bulletin donne des cumuls annuels inférieurs à ceux de juin dans quatre wilayas (El Bayadh, 23 créations en juin et 0 sur l'année ; Béchar, Mila et Tindouf pour les radiations ou les réactivations). Les nombres sont reproduits tels quels.

Contrôle : `python donnees/pme/controler.py`
