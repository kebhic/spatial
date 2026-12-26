# Notations {.unnumbered}

```{=latex}
\begingroup\small
```

Les vecteurs sont des colonnes. L'apostrophe désigne la transposée : $z'$ est la ligne qui correspond à $z$. La virgule sépare les décimales.

| Symbole | Sens | Chapitre |
|:---|:-------------|:--|
| $n$ | Nombre de territoires | 1 |
| $i$, $j$ | Deux territoires ; $i$ est celui qui reçoit, $j$ celui qui influence | 1 |
| $L$ | Nombre de liens du graphe de contiguïté | 1 |
| $\delta(i,j)$ | Ordre de contiguïté : plus petit nombre de liens entre $i$ et $j$ | 1 |
| $C$, $c_{ij}$ | Matrice de contiguïté : 1 si $i$ et $j$ se touchent, 0 sinon | 2 |
| $B$, $b_{ij}$ | Matrice de poids bruts, avant normalisation | 3, 6 |
| $W$, $w_{ij}$ | Matrice de pondération : poids de $j$ pour $i$ | 2 |
| $s_i$ | Somme de la ligne $i$ avant normalisation ; pour $C$, nombre de voisins de $i$ | 1, 2, 6 |
| $S$ | Matrice diagonale qui porte $s_1, \dots, s_n$ | 2, 5 |
| $y$ | Variable étudiée, une valeur par territoire | 2 |
| $\bar y$, $z$ | Moyenne de $y$ ; écarts à la moyenne, $z_i = y_i - \bar y$ | 8 |
| $Wy$ | Décalage spatial de $y$ | 2 |
| $\mathbf 1$ | Vecteur dont toutes les valeurs sont 1 | 2 |
| $I$ | Matrice identité, ou indice de Moran selon le contexte | 2, 3 |
| $D$, $d_{ij}$ | Distances entre $i$ et $j$, à vol d'oiseau | 3 |
| $\alpha$ | Puissance de la distance inverse ; au chapitre 8, seuil d'un test | 3, 8 |
| $R_T$ | Rayon de la Terre, 6 371 km | 3 |
| $k$ | Nombre de plus proches voisins ; au chapitre 1, un ordre | 1, 4 |
| $K$, $k_{ij}$ | Matrice des $k$ plus proches voisins | 4 |
| $r_j$ | Nombre de fois où $j$ est choisi | 4 |
| $R$, $r_{ij}$ | Distances par le réseau, du chemin le plus court | 5 |
| $\ell_{ij}$ | Longueur du lien direct entre $i$ et $j$ | 5 |
| $F$, $f_{ij}$ | Matrice de flux, de l'origine $i$ vers la destination $j$ | 5 |
| $W^{c}$, $W^{o}$ | Poids tirés des clients et des fournisseurs | 5 |
| $\tau$ | Rayon spectral | 6 |
| $\lambda$, $\omega$ | Valeurs propres : de $B$, et de $W$ | 4, 6 |
| $\rho$, $\hat\rho$ | Intensité de l'influence spatiale, et son estimation | 6 |
| $p$ | Probabilité critique d'un test | 8 |

: Principales notations {#tbl-notations}

Quelques lettres ont un sens **local**, limité à un paragraphe où il est rappelé : $m$, $q$, $t$, $u$, $v$ et $H$. Au chapitre 3, $\lambda_i$ et $\varphi_i$ sont une longitude et une latitude, et $s$ est un seuil de distance.

```{=latex}
\endgroup
```
