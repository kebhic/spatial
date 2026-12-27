# Notations {.unnumbered}

```{=latex}
\begingroup\small
```

Les vecteurs sont des colonnes. L'apostrophe désigne la transposée. Le chapeau désigne une estimation. La virgule sépare les décimales.

Presque tout le livre étudie le même modèle, le **SAR** : $y = \rho Wy + X\beta + \varepsilon$. Cinq voisins de ce modèle apparaissent aussi.

| Modèle | Équation | En mots |
|:-----|:--------------------|:----------|
| SAR | $y = \rho Wy + X\beta + \varepsilon$ | Une influence entre résultats |
| SLX | $y = X\beta + WX\theta + \varepsilon$ | Un effet direct des voisins |
| SEM | $y = X\beta + u$, $u = \lambda Wu + \varepsilon$ | Une cause cachée |
| SDM | $y = \rho Wy + X\beta + WX\theta + \varepsilon$ | Influence et effet direct |
| SDEM | $y = X\beta + WX\theta + u$, $u = \lambda Wu + \varepsilon$ | Effet direct et cause cachée |
| SAC | $y = \rho Wy + X\beta + u$, $u = \lambda Wu + \varepsilon$ | Influence et cause cachée |

: Les modèles cités {#tbl-modeles}

| Symbole | Sens | Chapitre |
|:---|:-------------|:---|
| $n$, $k$ | Nombre de territoires ; nombre de colonnes de $X$, constante comprise. Au chapitre 3, $k$ compte des pas ; au chapitre 8, des plus proches voisins | 1, 2 |
| $y$, $X$ | Variable à expliquer ; variables explicatives | 1 |
| $W$, $w_{ij}$ | Matrice de voisinage, normalisée par ligne : poids de $j$ pour $i$ | 1 |
| $\rho$, $\beta$ | Influence du résultat des voisins ; effets des caractéristiques propres | 1 |
| $\varepsilon$, $\sigma^2$ | Chocs indépendants, de moyenne nulle, et leur variance | 1 |
| $\sigma_i^2$ | Variance du choc du territoire $i$, quand elle change d'un lieu à l'autre | 7 |
| $V$ | Matrice $(I_n - \rho W)^{-1}$ | 1 |
| $A$, $A_{ii}$, $\bar A$ | $A = WV$ ; ses éléments diagonaux sont les **échos** ; leur moyenne | 1, 2 |
| $M$ | Matrice $I_n - X(X'X)^{-1}X'$ : retire ce que $X$ explique | 1 |
| $\ell$ | Log-vraisemblance. Au chapitre 7, $\ell_i$ est le poids de $i$ dans une pente | 2 |
| $I_S$, $I_C$ | Information du **signal** et information de la **carte** | 2 |
| $\omega_i$ | Valeurs propres de $W$ | 2, 3 |
| $\gamma$, $\kappa$ | Asymétrie et aplatissement des chocs | 4 |
| $D$ | Dispersion des échos. Au chapitre 7, matrice diagonale que l'on retire | 4 |
| $H$, $h$ | Instruments ; un seul instrument. Aux chapitres 7 et 8, $h$ est une portée ou un nombre de voisins | 5 |
| $F$ | Force des instruments à la première étape | 5 |
| $\theta$, $\lambda$ | Effet direct des caractéristiques des voisins ; dépendance des erreurs | 5, 6 |
| $e(\rho)$ | Résidus pour un réglage $\rho$ | 6 |
| $P$ | Matrice d'un moment quadratique : quels couples comparer | 6 |
| $J$ | Mesure du désaccord entre les moments, et test qui l'utilise | 6 |
| $K_{ij}$ | Poids d'un couple dans la marge de Conley | 7 |
| $\bar r$ | Corrélation moyenne de tous les couples | 8 |
| $R$ | Nombre d'essais d'une simulation. Au chapitre 8, nombre de groupes | 9 |

: Principales notations {#tbl-notations}

**Intervalle juste**, **couverture** : la part des intervalles à 95 % qui contiennent la vraie valeur. **Dispersion** : selon le tableau, l'écart-type des réponses, ou l'étendue de leur moitié centrale divisée par 1,349, qui lui est égale pour une loi normale.

D'autres lettres ont un sens **local**, rappelé dans le paragraphe qui les emploie.

```{=latex}
\endgroup
```
