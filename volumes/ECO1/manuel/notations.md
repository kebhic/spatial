# Notations {.unnumbered}

```{=latex}
\begingroup\small
```

Les vecteurs sont des colonnes. L'apostrophe désigne la transposée : $z'$ est la ligne qui correspond à $z$. Le chapeau désigne une estimation. La virgule sépare les décimales. Un nombre entre parenthèses, après une estimation, est son écart-type.

| Symbole | Sens | Chapitre |
|:---|:-------------|:--|
| $n$ | Nombre de territoires | 1 |
| $y$ | Variable à expliquer, une valeur par territoire | 1 |
| $X$, $x$ | Variables explicatives ; une seule variable | 1 |
| $\beta$, $\hat\beta$ | Coefficients, et leur estimation par les moindres carrés | 1 |
| $\alpha$ | Constante ; au chapitre 8, seuil d'un test | 2, 8 |
| $u$ | Erreurs, inconnues et parfois dépendantes | 1 |
| $e$ | Résidus, calculés : $e = y - X\hat\beta$ | 1 |
| $\sigma^2$ | Variance des erreurs ou des chocs | 1 |
| $I_n$ | Matrice identité | 1 |
| $W$, $w_{ij}$ | Matrice de voisinage, normalisée par ligne : poids de $j$ pour $i$ | 1 |
| $Wy$, $Wx$ | Moyennes de $y$ et de $x$ chez les voisins | 1, 3 |
| $I$ | Indice de Moran | 1 |
| $p$ | Probabilité critique d'un test | 1 |
| $G$, $n_g$, $\bar y_g$ | Nombre de zones, taille et moyenne de la zone $g$ | 2 |
| $\mathbf 1$ | Vecteur dont toutes les valeurs sont 1 | 3 |
| $\varepsilon$ | Chocs indépendants, de moyenne nulle | 3 |
| $\rho$ | Influence du résultat des voisins (canal y) | 3 |
| $\theta$ | Influence des caractéristiques des voisins (canal X) | 3 |
| $\lambda$ | Dépendance entre les erreurs voisines (canal erreurs) | 3 |
| $V$ | Matrice $(I_n - \rho W)^{-1}$, qui additionne toutes les vagues | 4 |
| $\tilde x$ | Écarts de $x$ à sa moyenne | 5 |
| $a_k$ | Regroupement de $x$ à $k$ pas ; $a_1$ est l'indice de Moran de $x$ | 5 |
| $g_{it}$ | Croissance de la wilaya $i$ l'année $t$, en % | 6 |
| $D_i$ | Aide reçue par le territoire $i$ : 1 si oui, 0 si non | 7 |
| $y_i(1)$, $y_i(0)$ | Résultats potentiels, avec et sans aide | 7 |
| $\tau$ | Effet causal de l'aide | 7 |
| $\kappa$ | Ce que les aides voisines retirent au territoire | 7 |
| $h_i$ | Levier du territoire $i$ | 8 |
| $\hat\beta_{(i)}$ | Pentes calculées sans le territoire $i$ | 8 |

: Principales notations {#tbl-notations}

D'autres lettres ont un sens **local**, rappelé dans le paragraphe qui les emploie.

```{=latex}
\endgroup
```
