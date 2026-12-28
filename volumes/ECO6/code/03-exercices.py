"""Recalcule les nombres du chapitre 3 d'ECO6 et de ses corrigés.   python volumes/ECO6/code/03-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("03.py")))
V3, W3, W, C, V, s, r, ret, ami, nom, BOU, MAT, RET, PRO, tri, FAM, e = (g[q] for q in "V3 W3 W C V s r ret ami nom BOU MAT RET PRO tri FAM e".split()); I = np.eye(48); inv = np.linalg.inv; k = nom.index; P = np.linalg.matrix_power
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(np.diag(V3) - 1, [1 / 6, 1 / 3, 1 / 6], 1e-9); egal(np.diag(P(W3, 2)) / 4, [1 / 8, 1 / 4, 1 / 8], 1e-9); egal(np.diag(P(W3, 4)) / 16, [1 / 32, 1 / 16, 1 / 32], 1e-9); egal(np.diag(P(W3, 3)), 0, 1e-9); egal(np.diag(P(W, 2)), ami, 1e-9)
# Propositions
for q in (.2, .52, .9, -.3, -.9): d = np.diag(inv(I - q * W)); assert (d >= 1).all() and (d <= 1 / (1 - q * q) + 1e-12).all()
for q in PRO.values(): egal(q[0], q[1], .004)
B = np.sqrt(W * W.T); egal(np.diag(P(B, 5)), np.diag(P(W, 5)), 1e-9)
b, t, q = 1.3, -.9, -.4; Z = inv(I - q * W); egal(np.diag(Z @ (b * I + t * W)) - b, (b + t / q) * (np.diag(Z) - 1), 1e-9)
for i in (0, 17): m = np.arange(48) != i; q = r ** 2 * W[i, m] @ np.linalg.solve(np.eye(47) - r * W[np.ix_(m, m)], W[m, i]); egal(1 / (1 - q), V[i, i], 1e-9)
# Tableaux
egal(100 * np.array([ret.mean(), 1 / (1 - r * r) - 1]), [7.9, 38], .51); vs = lambda n: (C[k(n)] @ s) / s[k(n)]
for n, a, b, c in (("Guelma", 6, 4.3, 10.8), ("Sidi Bel Abbes", 7, 4.6, 10.4), ("Bechar", 4, 4.8, 10.0), ("Saida", 4, 7.0, 5.4), ("Laghouat", 4, 7.25, 5.1)): egal([s[k(n)], vs(n), 100 * ret[k(n)]], [a, b, c], .051)
o = np.argsort(-ret); assert nom[o[0]] == "Guelma" and nom[o[-1]] == "Laghouat"; assert C[k("Laghouat"), k("Djelfa")] and C[k("Laghouat"), k("El Bayadh")] and s[k("Djelfa")] == s[k("El Bayadh")] == 8; egal([np.corrcoef(ret, s)[0, 1], np.corrcoef(ret, ami)[0, 1]], [0, .95])
for q, w in ((r, (72, 12, 9, 3, 2)), (.77, (49, 12, 14, 7, 6)), (-r, (107, -18, 14, -5, 3))): egal(100 * np.array(BOU[q][1][:5]) / BOU[q][0], w, .51)
egal(100 * BOU[-r][0], 5.3, .051); assert round(tri.sum() / 3) == 70; egal([100 * (np.trace(inv(I - q * W)) / 48 - 1) for q in (.23, .77)], [1, 25], .51)
z = RET["industrie", "SAR"]; T = z[0] / (1 - z[2]); egal([100 * z[0] / T, 100 * (z[3] - z[0]) / T, 100 * (T - z[3]) / T], [48, 4, 49], .51); egal(T, -1.32)
for q, w in {("industrie", "SAR"): (-.629, -.679, -.050, 8), ("industrie", "SDM"): (-.596, -.650, -.054, 9), ("PME", "SDM"): (-.363, -.330, .033, -9), ("eau", "SDM"): (.154, .124, -.030, -19)}.items(): z = RET[q]; egal([z[0], z[3], z[3] - z[0]], w[:3], 6e-4); egal(100 * (z[3] / z[0] - 1), w[3], .51); egal(z[3] - z[0], z[5], 1e-9)
for q, w in {"Contiguïté": (7.0, 4.5, 9.5), "3 plus proches": (8.4, 0, 13.2), "10 plus proches": (3.0, .3, 4.5), "Seuil de 722 km": (1.8, .8, 14.7), "Distance inverse": (1.5, .3, 2.6)}.items(): egal(100 * np.array(MAT[q]), w, .051)
M = FAM["3 plus proches"] > 0; a = k("Adrar"); assert {nom[i] for i in np.flatnonzero(M[a])} == {"Bechar", "Naâma", "Ghardaia"} and {nom[i] for i in np.flatnonzero(M[:, a])} == {"Tamanrasset", "Tindouf"}; R = M[a].copy()
for _ in range(48): R |= R @ M
assert not R[[a, k("Tamanrasset"), k("Tindouf")]].any()                                                       # du nord, aucun chemin vers ces deux-là
d = np.diag(inv(I - .5 * FAM["Seuil de 722 km"])); assert nom[d.argmax()] == "Illizi"
# Corrigés
E = np.array([[0, 1, 1, 1], [1, 0, 0, 0], [1, 0, 0, 0], [1, 0, 0, 0.]]); E /= E.sum(1, keepdims=True); d = np.diag(inv(np.eye(4) - .6 * E)); egal(d[:2], [1.5625, 1.1875], 1e-9); egal(1 - 1 / d[1], .158, 6e-4); egal([.05 / .63, .05 / 1.32, .64 / 1.32], [.08, .04, .48])
egal([(2 - 2.5) * .05, 2 - .025], [-.025, 1.975], 1e-9); egal([.25 * .2, 1 / .75 - 1, .81 * .2, 1 / .19 - 1], [.05, .33, .16, 4.26])
print("Tous les nombres du chapitre 3 d'ECO6 et de ses corrigés sont confirmés.")
