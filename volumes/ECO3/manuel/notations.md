# Notations {.unnumbered}

```{=latex}
\begingroup\small
```

Les vecteurs sont des colonnes. L'apostrophe désigne la transposée. Le chapeau désigne une estimation. La virgule sépare les décimales.

| Modèle | $\rho$ | $\theta$ | $\lambda$ | Équation, sans la constante | Chapitre |
|:-----|:--:|:--:|:--:|:--------------------|:----|
| Linéaire | | | | $y = X\beta + \varepsilon$ | 1 |
| SLX | | ● | | $y = X\beta + WX\theta + \varepsilon$ | 2 |
| SAR | ● | | | $y = \rho Wy + X\beta + \varepsilon$ | 3 |
| SEM | | | ● | $y = X\beta + u$, $u = \lambda Wu + \varepsilon$ | 4 |
| SDM | ● | ● | | $y = \rho Wy + X\beta + WX\theta + \varepsilon$ | 6 |
| SDEM | | ● | ● | $y = X\beta + WX\theta + u$, $u = \lambda Wu + \varepsilon$ | 7 |
| SAC | ● | | ● | $y = \rho Wy + X\beta + u$, $u = \lambda Wu + \varepsilon$ | 8 |
| GNS | ● | ● | ● | $y = \rho Wy + X\beta + WX\theta + u$, $u = \lambda Wu + \varepsilon$ | 9 |

: Les huit modèles. Un point signale un canal ouvert {#tbl-huit}

Le **SMA**, au chapitre 5, remplace l'équation des erreurs du SEM par $u = \lambda W\varepsilon + \varepsilon$.

| Symbole | Sens | Chapitre |
|:---|:-------------|:---|
| $n$ | Nombre de territoires | 1 |
| $k$ | Nombre de variables ; au chapitre 9, nombre de paramètres dans l'AIC ; au chapitre 10, capital par travailleur | 1, 9, 10 |
| $y$ | Variable à expliquer, une valeur par territoire | 1 |
| $X$, $x$, $x_k$ | Variables explicatives ; une seule variable ; la variable $k$ | 1 |
| $\alpha$, $\mathbf 1$ | Constante, et vecteur dont toutes les valeurs sont 1 | 1 |
| $\beta$, $\beta_k$ | Effets des caractéristiques du territoire lui-même | 1 |
| $W$, $w_{ij}$ | Matrice de voisinage, normalisée par ligne : poids de $j$ pour $i$ | 1 |
| $\rho$ | Influence du résultat des voisins : la **vague** | 1, 3 |
| $\theta$, $\theta_k$ | Influence des caractéristiques des voisins | 1, 2 |
| $\lambda$ | Dépendance entre les erreurs voisines : la **pluie** | 1, 4 |
| $u$ | Erreurs, parfois dépendantes | 1 |
| $\varepsilon$, $\sigma^2$ | Chocs indépendants, de moyenne nulle, et leur variance | 1 |
| $L$, $LR$ | Log-vraisemblance maximale, et rapport de vraisemblance $2(L_1 - L_0)$ | 1 |
| $p$ | Probabilité critique d'un test | 1 |
| $c_j$ | Somme de la colonne $j$ de $W$ : ce que $j$ envoie | 2 |
| $V$ | Matrice $(I_n - \rho W)^{-1}$ ; aux chapitres 4 et 7, $(I_n - \lambda W)^{-1}$ | 3, 4, 7 |
| $\bar v$ | Moyenne de la diagonale de $V$ | 3 |
| $\omega_i$ | Valeurs propres de $W$ | 3 |
| $S_k$ | Matrice des effets de $x_k$ : l'effet de $j$ sur $i$ est en ligne $i$, colonne $j$ | 6 |
| $\Delta_m$, $w_m$ | Écart d'AICc et poids du modèle $m$ | 9 |

: Principales notations {#tbl-notations}

D'autres lettres ont un sens **local**, rappelé dans le paragraphe qui les emploie. C'est le cas de $\gamma$, de $z$ et de $a$, $b$, $c$.

```{=latex}
\endgroup
```
