# Plan d'analyse, écrit avant le calcul

Étude du chapitre 8 d'ECO1. Déposé dans le dépôt **avant** d'avoir calculé quoi que ce soit sur les créations de 2017 à 2022. La date du dépôt fait foi.

**Ce que je sais déjà.** J'ai étudié le nombre total de PME par wilaya, de 2003 à 2022 (chapitres 5 à 7). Je n'ai pas étudié les créations de 2020. Je sais seulement que les colonnes sont remplies, et qu'une wilaya affiche zéro création fin 2020.

## Question

En 2020, le taux de création de PME a-t-il baissé davantage dans les wilayas les plus urbaines ?

**Raison de le penser.** Les fermetures et le confinement touchent surtout les commerces et les services, qui se concentrent en ville. Les premières wilayas confinées, Blida et Alger, sont très urbaines.
**Raison d'en douter.** Les fermetures de commerces ont concerné tout le pays, et le bâtiment, très présent hors des villes, s'est aussi arrêté.

## Mesures

- Taux de création : t(a) = 1 000 x créations de l'année a / PME à la fin de l'année a-1.
- Résultat : y = t(2020) - t(2019).
- Variable étudiée : taux d'urbanisation de 2008, en dizaines de points.
- Contrôle : logarithme du nombre de PME pour 1 000 habitants, fin 2018.
- Territoires : les 48 wilayas. Voisinage : frontière commune, poids normalisés par ligne.

## Précision attendue

Calculée sur les variations annuelles de 2010 à 2014 seulement : l'écart-type de la pente est compris entre 1,1 et 2,0, en moyenne 1,6. L'étude peut donc détecter un effet d'environ 2,8 x 1,6 = 4,5. Un effet de 5 créations pour 1 000 PME, par dizaine de points d'urbanisation, est jugé important.

## Calcul principal, un seul

Moindres carrés, écarts-types robustes HC3, loi de Student à 45 degrés de liberté, seuil 5 %, test bilatéral.

Ensuite, indice de Moran des résidus, 9 999 permutations, seuil 5 % (unilatéral, regroupement). S'il est net, le résultat principal devient celui du modèle à erreurs spatiales, et les deux sont montrés.

## Contrôles, tous publiés quel que soit leur résultat

1. Placebo : même calcul avec t(2019) - t(2017). La pente doit être proche de zéro. (2018 manque : le bulletin du second semestre n'est pas dans la collection.)
2. Pondération par le nombre de PME.
3. Sans les wilayas de moins de 2 000 PME fin 2019.
4. Sans les wilayas du Sud.
5. Avec l'urbanisation des wilayas voisines.
6. Erreurs spatiales, voisinage par frontière, puis par les 5 plus proches chefs-lieux.
7. En retirant chaque wilaya, une par une.
8. Sans les wilayas où les comptes ne se bouclent pas : PME fin 2020 = PME fin 2019 + créations - radiations + réactivations.

Question secondaire, annoncée comme telle : le rebond, t(2021) - t(2020).

## Règle de conclusion

- « Les données vont dans le sens de la question » si la pente principale est négative et nette, si elle reste négative dans tous les contrôles 2 à 8, et si le placebo n'est pas net.
- « Pas d'effet important » si l'intervalle à 95 % ne contient ni -5 ni une valeur plus basse.
- Sinon : « les données ne permettent pas de trancher ».

Aucune conclusion causale : l'urbanisation n'est pas tirée au sort.

---

**Correction du 26 décembre 2026, après le calcul.** Le texte ci-dessus est inchangé. L'affirmation « avant d'avoir calculé quoi que ce soit sur les créations de 2017 à 2022 » est trop forte : un indice de Moran avait été calculé sur le taux de création de 2022 pendant la préparation de l'Atlas, et les colonnes avaient servi à des contrôles de saisie, dont le bouclage des comptes (contrôle 8) et l'incohérence de juin 2022. Le lien entre les créations de 2020 et l'urbanisation n'avait pas été examiné.
