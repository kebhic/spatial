# Notations {.unnumbered}

```{=latex}
\begingroup\small
```

Les vecteurs sont des colonnes. L'apostrophe désigne la transposée. Le chapeau désigne une estimation. La virgule sépare les décimales.

| Modèle | Équation | Matrice des effets d'une variable |
|:-----|:--------------------|:----------|
| SLX | $y = X\beta + WX\theta + \varepsilon$ | $\beta I_n + \theta W$ |
| SDEM | $y = X\beta + WX\theta + u$, $u = \lambda Wu + \varepsilon$ | $\beta I_n + \theta W$ |
| SEM | $y = X\beta + u$, $u = \lambda Wu + \varepsilon$ | $\beta I_n$ |
| SAR | $y = \rho Wy + X\beta + \varepsilon$ | $\beta V$ |
| SDM | $y = \rho Wy + X\beta + WX\theta + \varepsilon$ | $V(\beta I_n + \theta W)$ |

: Les modèles cités, et leurs effets {#tbl-modeles}

| Symbole | Sens | Chapitre |
|:---|:-------------|:---|
| $n$ | Nombre de territoires | 1 |
| $y$, $X$ | Variable à expliquer ; variables explicatives | 1 |
| $W$, $w_{ij}$ | Matrice de voisinage, normalisée par ligne sauf mention contraire ; ses éléments | 1 |
| $\beta$, $\theta$ | Coefficients des caractéristiques propres, et de celles des voisins | 1 |
| $\rho$, $\lambda$ | Écho du résultat des voisins ; dépendance des erreurs | 1 |
| $V$ | $(I_n - \rho W)^{-1}$ | 2 |
| $S$, $S_{ij}$ | Matrice des effets ; effet sur $y_i$ quand $x_j$ monte de 1 | 1 |
| $s_i$ | Nombre de voisins de $i$ | 2 |
| $f_{ij}$, $q_i$ | Chance de passer un jour par $j$ en partant de $i$ ; chance de revenir en $i$ | 2, 3 |
| $k$ | $\beta + \theta/\rho$ au chapitre 4. Ailleurs, un nombre de pas ou d'années | 4 |
| $p_i$ | Poids de la wilaya $i$, de somme 1 | 4 |
| $\bar v(\rho)$ | Moyenne de la diagonale de $V$ | 5 |
| $LR(c)$ | Rapport de vraisemblance pour « l'effet vaut $c$ » ; seuil 3,84 | 5 |
| $SCR$ | Somme des carrés des résidus | 5 |
| $\tau$, $\eta$ | Inertie ; écho de l'année d'avant | 7 |
| $\mu$, $\alpha_t$ | Effets propres à chaque wilaya ; effets propres à chaque année | 7 |
| $S_0$, $S_\infty$ | Effets de court terme et de long terme | 7 |
| $\rho^*$, $\beta^*$ | Écho et coefficient du SAR qui décrit l'équilibre | 7 |
| $g$ | Part du chemin qui reste après un an. Au chapitre 5, $g(\rho)$ est l'indirect d'un SAR, divisé par $\beta$ | 5, 7 |
| $G$ | Grossissement d'une carte | 8 |

: Principales notations {#tbl-notations}

**Direct, indirect, total** : moyennes de ce que chaque territoire garde, reçoit des autres, et obtient en tout. **Couverture** : la part des intervalles à 95 % qui contiennent la vraie valeur.

Les variables à expliquer sont en logarithmes. L'analphabétisme est compté par tranche de 10 points, sauf quand le texte dit « un point ». Un effet de −1,32 pour 10 points de plus devient alors +13,2 % pour un point de moins, environ.

D'autres lettres ont un sens **local**, rappelé dans le paragraphe qui les emploie.

```{=latex}
\endgroup
```
