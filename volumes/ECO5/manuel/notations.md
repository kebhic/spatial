# Notations {.unnumbered}

```{=latex}
\begingroup\small
```

Les vecteurs sont des colonnes. L'apostrophe désigne la transposée. Le chapeau désigne une estimation. La virgule sépare les décimales.

Presque tout le livre compare la régression ordinaire, $y = X\beta + \varepsilon$, à quatre modèles spatiaux.

| Modèle | Équation | En mots |
|:-----|:--------------------|:----------|
| SAR | $y = \rho Wy + X\beta + \varepsilon$ | Une influence entre résultats |
| SLX | $y = X\beta + WX\theta + \varepsilon$ | Un effet direct des voisins |
| SEM | $y = X\beta + u$, $u = \lambda Wu + \varepsilon$ | Une cause cachée |
| SDM | $y = \rho Wy + X\beta + WX\theta + \varepsilon$ | Influence et effet direct |

: Les modèles cités {#tbl-modeles}

| Symbole | Sens | Chapitre |
|:---|:-------------|:---|
| $n$, $k$ | Nombre de territoires ; nombre de colonnes de $X$, constante comprise. Au chapitre 7, $k$ compte **tous** les paramètres, variance comprise | 1, 7 |
| $y$, $X$ | Variable à expliquer ; variables explicatives | 1 |
| $W$, $WX$, $Wy$ | Matrice de voisinage, normalisée par ligne ; moyennes des voisins | 1 |
| $\beta$, $\theta$ | Effets des caractéristiques propres, et de celles des voisins | 1 |
| $\rho$, $\lambda$ | Influence du résultat des voisins ; dépendance des erreurs | 1 |
| $\varepsilon$, $\sigma^2$ | Chocs indépendants, de moyenne nulle, et leur variance | 1 |
| $M$, $e$, $s^2$ | $M = I_n - X(X'X)^{-1}X'$ ; résidus $e = My$ ; variance $s^2 = e'e/n$ | 1, 2 |
| $I$ | Indice de Moran des résidus. Avec un indice en bas, $I_n$ est la matrice identité, et $I_x$ l'indice de la variable $x$ | 1, 6 |
| $p$ | Probabilité critique. Au chapitre 7, $p_m$ est le poids d'un modèle | 1, 7 |
| $d_\lambda$, $d_\rho$ | Pentes de la vraisemblance vers le SEM et vers le SAR | 2 |
| $LM_\lambda$, $LM_\rho$ | Tests du multiplicateur de Lagrange. Une étoile désigne la version robuste | 2, 3 |
| $T$, $D$ | Ce que la carte donne à la variance des pentes ; ce que les voisines apportent de neuf | 2, 3 |
| $a$ | Part audible, $D/(T + D)$. Ailleurs, une constante | 3 |
| $L$, $LR$, $\mathcal W$ | Log-vraisemblance maximale ; rapport de vraisemblance ; test de Wald | 4 |
| $g_i$, $BP$, $K$ | Taille d'une surprise ; tests de Breusch-Pagan et de Koenker | 6 |
| $F_j$, $R_j^2$ | Facteur d'inflation de la variance ; part de la variable $j$ expliquée par les autres | 6 |
| AIC, AICc, BIC | Critères : le plus petit est préféré | 7 |
| $H$, $h_{ii}$ | $H = X(X'X)^{-1}X'$ ; levier du territoire $i$ | 7, 8 |
| $G_i$, $E$ | Territoires cachés pour prédire $i$ ; erreur d'examen | 8 |
| $\Omega$ | Forme des liens entre territoires | 8 |

: Principales notations {#tbl-notations}

**Fausse alerte** : un test sonne alors qu'il n'y a rien. **Puissance** : la probabilité de sonner quand il y a quelque chose. **Couverture** : la part des intervalles à 95 % qui contiennent la vraie valeur.

**Effet total** : la pente propre, plus celle des voisines, et l'écho s'il y en a un. Les variables à expliquer sont en logarithmes, et l'analphabétisme est compté par tranche de 10 points.

D'autres lettres ont un sens **local**, rappelé dans le paragraphe qui les emploie.

```{=latex}
\endgroup
```
