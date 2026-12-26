"""Recalcule les nombres du chapitre 7 et de ses corrigés.   python volumes/ECO2/code/07-exercices.py"""
import contextlib, io, runpy, warnings
from pathlib import Path
import numpy as np
warnings.simplefilter("ignore")
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("07.py")))
lig, att, gr, mor, fo, fe, moran, maxi, W6, B6, y6, N, C, A, K4, y, nom, prox, seuil, S, W0, iso, R, T = (g[k] for k in ("par_ligne", "atteint", "groupes", "morceaux", "forts", "fermes", "moran", "maximum", "W6", "B6", "y6", "N", "C", "A", "K4", "y", "nom", "proches", "seuil", "S", "W0", "iso", "R", "T"))
def egal(a, b, tol=6e-4): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
inv = lambda W, r: np.linalg.inv(np.eye(len(W)) - r * W); un = lambda n: np.ones((n, 1))
# Texte : petits exemples
egal(W6 @ y6, [20, 20, 20, 60, 40, 0]); M = np.zeros((6, 6)); M[:3, :3] = [[7/6, 2/3, 1/6], [1/3, 4/3, 1/3], [1/6, 2/3, 7/6]]; M[3:5, 3:5] = [[4/3, 2/3], [2/3, 4/3]]; M[5, 5] = 1; egal(inv(W6, .5), M, 1e-9)
egal(np.sort(np.linalg.eigvals(W6).real), [-1, -1, 0, 0, 1, 1], 1e-6); egal(inv(N, .7), [[1, .7, .49], [0, 1, .7], [0, 0, 1]], 1e-9)
# Texte : propositions, sur des matrices tirées au hasard
h = np.random.default_rng(7)
for _ in range(200):
    n = 9; Z = (h.random((n, n)) < .14) * h.random((n, n)); np.fill_diagonal(Z, 0); W = lig(Z); assert ((inv(W, .6) > 1e-13) == att(Z)).all()              # où va un choc
    Y = Z + Z.T; W = lig(Y); assert n - np.linalg.matrix_rank(np.eye(n) - W, tol=1e-9) == sum(len(c) > 1 for c in mor(Y)) and mor(Y) == fo(Y)          # compter les morceaux ; exercice 6
    s = Y.sum(1) == 0; egal(np.linalg.solve(np.eye(n) - .5 * W, 3 * np.ones(n)), np.where(s, 3, 6), 1e-9)                                               # deux moyennes
    U = np.triu(Z, 1); egal(np.linalg.det(np.eye(n) - 5 * U), 1, 1e-9)                                                                                  # sans boucle
# Texte : les 48 wilayas
seul = lambda B: int(((B + B.T).sum(1) == 0).sum())
for B, a in ((C, (0, 1, 1)), (S, (12, 13, 13)), (seuil(150), (8, 11, 11)), (seuil(300), (4, 5, 5)), (prox(1), (0, 15, 33)), (K4, (0, 1, 6)), (A, (26, 27, 27))): assert (seul(B), len(mor(B)), len(fo(B))) == a, a
F = fo(K4); assert [len(c) for c in F] == [36, 7, 2, 1, 1, 1] and {nom[i] for i in F[1]} >= {"Djelfa", "Ouargla", "El Oued"} and {nom[i] for i in F[2]} == {"Tamanrasset", "Illizi"} and {nom[c[0]] for c in F[3:]} == {"Adrar", "Béchar", "Tindouf"}
for v, k in (("Béjaïa", 47), ("Djelfa", 11), ("Adrar", 3), ("Tamanrasset", 1), ("Tindouf", 0)): assert T[:, nom.index(v)].sum() - 1 == k
sud = [i for c in F[1:] for i in c]; assert not T[np.ix_(F[0], sud)].any() and T[np.ix_(sud, F[0])].all() and att(C).all()
o = ~iso; egal([maxi(W0, y, un(48)), maxi(W0, y, np.column_stack([un(48), iso])), maxi(lig(S[np.ix_(o, o)]), y[o], un(36)), maxi(lig(R), y, un(48)), maxi(lig(C), y, un(48)), maxi(K4 / 4, y, un(48))], [.092, .500, .552, .401, .490, .480])
egal([y[iso].mean(), y[o].mean()], [22.6, 23.4], .05); egal([moran(W0, y), moran(W0, y, True)], [.2940, .2205], 6e-5); assert W0.sum().round(9) == 36
assert [len(c) for c in mor(R)] == [37, 5, 4, 2] and seul(R) == 0
# Corrigés
def liens(n, L, dirige=False):
    B = np.zeros((n, n))
    for i, j in L: B[i, j] = 1; B[j, i] = max(B[j, i], 0 if dirige else 1)
    return B
B = liens(7, [(0, 1), (1, 2), (3, 4), (4, 5), (3, 5)]); assert [len(c) for c in mor(B)] == [3, 3, 1] and (abs(np.linalg.eigvals(lig(B)) - 1) < 1e-9).sum() == 2     # 1
egal(.2940 * 36 / 48, .2205, 1e-9); egal([10 / .4, 10 * .6 / .4], [25, 15], 1e-9)                                                                                    # 3, 4
Q = liens(4, [(0, 1), (1, 2), (2, 0), (3, 0)], True); assert [len(c) for c in fo(Q)] == [3, 1]; egal(inv(Q, .5)[:, 0], [8/7, 2/7, 4/7, 4/7], 1e-9); egal(inv(Q, .5)[:, 3], [0, 0, 0, 1], 1e-9)   # 5
egal(inv(N, 2), [[1, 2, 4], [0, 1, 2], [0, 0, 1]], 1e-9)                                                                                                             # 7
m = [c for c in mor(seuil(150)) if len(c) > 1]; assert [len(c) for c in m] == [36, 2, 2] and {frozenset(nom[i] for i in c) for c in m[1:]} == {frozenset(("Laghouat", "Djelfa")), frozenset(("El Bayadh", "Naâma"))}
assert (abs(np.linalg.eigvals(lig(seuil(150))) - 1) < 1e-7).sum() == 3                                                                                                # 8
print("Tous les nombres du chapitre 7 et de ses corrigés sont confirmés.")
