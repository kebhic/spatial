# Crédits publics pour l'eau, par wilaya, 2006 à 2017

Source : douze classeurs « Situation des crédits de paiements », un par année, transmis par H. Kebieche. **L'organisme d'origine reste à préciser.** Les classeurs et leurs 7 387 lignes ne sont pas reproduits ici : seuls les totaux par wilaya, année et sous-secteur le sont.

- `credits_48.csv` : `dotation_kda` (crédits accordés) et `consommation_kda` (crédits dépensés), en milliers de dinars courants. 48 wilayas, 12 années, 5 sous-secteurs, soit 2 880 lignes.
- `centre.csv` : mêmes montants pour l'administration centrale, l'ANBT, l'ANRH, l'ONID, l'ADE et l'ONA, sans détail géographique.

Sous-secteurs, d'après le numéro de chapitre budgétaire
- `eau_potable` : 323 et 341 ; `assainissement` : 342 ; `forages` : 322 ; `retenues` (retenues collinaires) : 333 ; `autre` : tous les autres (études, bâtiments, irrigation, voirie, barrages…).
- Quelques lignes portent un libellé qui contredit le numéro de chapitre, surtout à Khenchela en 2016. Le numéro a été suivi.

Choix et limites
- L'unité est imprimée « u=103 DA » : l'exposant a été perdu, il faut lire 10³ DA.
- Une case vide compte pour zéro. Cinq dotations négatives (Oum El Bouaghi en 2010, Tamanrasset en 2014), sans doute des annulations, sont conservées. Sept lignes de même intitulé sont additionnées.
- La consommation dépasse la dotation dans 126 lignes des wilayas, et dans 4 totaux annuels (Biskra et Boumerdès en 2006, Tamanrasset en 2008 et 2009).
- Le classeur de 2017 contient presque deux fois moins de lignes que celui de 2016.

Contrôle : `python donnees/eau/controler.py`
