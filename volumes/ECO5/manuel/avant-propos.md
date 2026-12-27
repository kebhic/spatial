# Avant-propos {.unnumbered}

Un détecteur de fumée sonne. Y a-t-il un feu ? Où ? Ou bien quelqu'un fait-il seulement griller du pain ?

En économétrie spatiale, on vit la même chose. Un test sonne : quelque chose, sur la carte, n'est pas expliqué. Mais une influence entre voisines, une cause cachée et une variable oubliée font la **même fumée**. Ce livre apprend à chercher le feu, sans se tromper de porte.

Chaque chapitre a une image : le détecteur, la colline dans le brouillard, le casque antibruit, la valise, les thermomètres, le costume, l'examen. Derrière chaque image, il y a une formule et sa démonstration.

Trois études sur l'Algérie reviennent dans tous les chapitres : la densité de petites et moyennes entreprises, l'emploi industriel, et les crédits publics pour l'eau. On juge ainsi les **mêmes données** avec huit outils.

## À qui s'adresse ce livre ? {.unnumbered}

Aux étudiants de master en économie, et à ceux qui préparent un mémoire ou un article avec des données localisées. Il faut connaître la régression linéaire, le calcul matriciel et les bases des probabilités. Le volume ECO3, *Modèles spatiaux en coupe transversale*, présente les modèles. Le volume ECO4, *Estimer un modèle spatial*, explique comment les estimer. Celui-ci explique comment les **juger**.

## Comment le lire ? {.unnumbered}

| Chapitres | Question |
|:--|:----------|
| 1 | Reste-t-il quelque chose sur la carte ? |
| 2 et 3 | Quel modèle essayer ? Les tests de Lagrange, puis leurs versions robustes |
| 4 | Un modèle plus simple suffit-il ? |
| 5 | Par où commencer : petit ou grand modèle ? |
| 6 | Les chocs sont-ils de même taille ? Les variables se confondent-elles ? |
| 7 et 8 | Quel modèle garder, et le résultat est-il solide ? |

: Le chemin du livre {#tbl-chemin}

- **Pour une première lecture**, lire les chapitres 1, 2, 5 et 8. On peut sauter les démonstrations.
- **Pour un cours**, compter une séance par chapitre, avec son diaporama.
- **Pour un mémoire**, commencer par le tableau « Le volume en une page », à la fin du chapitre 8. Puis lire l'encadré « Que faire, alors ? » des chapitres 5 à 8.
- **Pour juger l'article d'un autre**, faire le dernier exercice de chaque chapitre : c'est souvent un petit rapport de lecture.

Les corrigés sont dans l'annexe A, les programmes dans l'annexe B, et les sources des données dans l'annexe C. Le site <https://kebhic.github.io/spatial/> donne les mêmes chapitres avec des ateliers interactifs, les diaporamas, les données et les programmes. L'adresse de chaque chapitre figure sous son titre.

## Ce que le livre conclut sur l'Algérie {.unnumbered}

**Entreprises et industrie.** Là où les wilayas voisines ont beaucoup d'analphabétisme, il y a moins d'entreprises et moins d'emplois industriels. Ce lien résiste à presque toutes les définitions du voisinage. Ce n'est **pas** la preuve d'une cause.

**Industrie, encore.** Une influence directe d'une wilaya sur l'autre reste possible, mais ce résultat est fragile. **Eau.** Avec nos variables, on ne sait pas : le résultat dépend de la matrice, et parfois d'une seule wilaya.

## Ce qui est réel, ce qui est inventé, ce qui reste à relire {.unnumbered}

Les données sur l'Algérie sont réelles, et leur source est citée. Les petits exemples calculés à la main sont inventés, et les mondes fabriqués par ordinateur sont simulés. Le texte le dit à chaque fois.

Les études sur l'Algérie **illustrent** les méthodes. Elles ne prouvent aucune cause. Les limites utilisées sont celles des **48 wilayas** de 2008, année du recensement employé. L'Algérie a depuis changé de découpage.

Quelques mots et quelques règles sont propres à ce livre : la **part audible**, la **secousse**, la règle « **voisines d'abord** », les **jumeaux**, l'**indulgence** et l'**examen**. Ils aident à comprendre ; ils ne remplacent pas les termes de la littérature.

Ceci est une **première version, en attente de relecture**. Les nombres du texte et des corrigés sont recalculés par des programmes. Les démonstrations et les résumés d'articles doivent encore être relus. Les remarques sont bienvenues : <https://github.com/kebhic/spatial/issues>.
