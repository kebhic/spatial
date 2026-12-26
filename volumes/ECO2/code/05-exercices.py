"""Recalcule les nombres du chapitre 5 et de ses corrigés.   python volumes/ECO2/code/05-exercices.py"""
import contextlib, csv, io, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("05.py")))
dij, res, norm, inv, pp, moran, D4, D4b, F3, y3, vol, route, y, nom, A, F, We, Wm, pays, pib = (g[k] for k in ("dijkstra", "reseau", "normaliser", "inverse", "plus_proches", "moran", "D4", "D4b", "F3", "y3", "vol", "route", "y", "nom", "A", "F", "We", "Wm", "pays", "pib"))
def egal(a, b, tol=6e-4): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
tous = lambda L: np.array([dij(L, s) for s in range(len(L))])
R = lambda a, b, M=route: M[nom.index(a), nom.index(b)]
# Texte : les quatre villes et les camions
egal(D4, [[0, 10, 25, 30], [10, 0, 15, 20], [25, 15, 0, 5], [30, 20, 5, 0]]); egal(inv(D4)[0], [0, 15/26, 6/26, 5/26]); egal(D4b[0], [0, 10, 12, 17]); assert (D4b <= D4).all()
egal(norm(F3) @ y3, [25, 25, 17.5]); egal(norm(F3.T), [[0, .8, .2], [2/3, 0, 1/3], [1/3, 2/3, 0]]); egal(norm(F3.T) @ y3, [24, 20, 16.7], .04)
# Texte : l'Algérie
for a, b, v, r, q in (("Alger", "Béjaïa", 178, 205, 1.15), ("Béjaïa", "Jijel", 61, 82, 1.35), ("Béjaïa", "Sétif", 69, 96, 1.38), ("Tamanrasset", "Illizi", 508, 645, 1.27), ("Alger", "Tamanrasset", 1568, 1870, 1.19), ("Bordj Bou Arreridj", "M'Sila", 45, 189, 4.17)):
    egal([R(a, b, vol), R(a, b)], [v, r], .51); egal(R(a, b) / R(a, b, vol), q, 6e-3)
h = np.triu_indices(48, 1); q = route[h] / vol[h]; egal(np.median(q), 1.25, 6e-3); assert q.min() > 1
for i in range(48): assert (route <= route[:, [i]] + route[[i], :] + .11).all()                          # inégalité triangulaire, aux arrondis près
assert int((pp(vol, 4) * pp(route, 4)).sum()) == 156
for f, a, b in ((lambda D: pp(D, 4) / 4, .282, .215), (inv, .055, .042), (lambda D: inv(D, 2), .175, .157)): egal([moran(f(vol), y), moran(f(route), y)], [a, b])
i = nom.index("Tamanrasset"); assert A.sum() == 74 and (A.sum(1) == 0).sum() == 26 and A[nom.index("Alger")].sum() == 20 and A[i, nom.index("Alger")] == 1 and A[nom.index("Tindouf")].sum() == 0
# Texte : contrôle avec la table du Logistics Cluster, https://d10.dlca.logcluster.org/node/4914, lue le 26 décembre 2026
V = ["Alger", "Oran", "Constantine", "Sétif", "Annaba", "Ouargla", "Béjaïa", "Tindouf"]
T = [[415, 390, 266, 568, 795, 244, 1818], [790, 667, 968, 861, 644, 1476], [127, 170, 617, 236, 1958], [306, 606, 108, 1836], [793, 415, 2137], [698, 1739], [1901]]
e = {(V[a], V[a + 1 + b]): R(V[a], V[a + 1 + b]) / t - 1 for a, l in enumerate(T) for b, t in enumerate(l)}
assert len(e) == 28; egal(np.median(list(e.values())), -.05, 5e-3); p = min(e, key=e.get); assert p == ("Annaba", "Béjaïa"); egal(e[p], -.29, 6e-3)
# Texte : le commerce
d = pays.index("DZA"); eu = [pays.index(k) for k in ("ITA", "ESP", "FRA")]; egal(100 * We[d, eu], [46.4, 26.6, 23.9], .06); egal(100 * We[d, eu].sum(), 97.0, .06); egal(100 * Wm[d, pays.index("FRA")], 58.3, .06)
assert We[d].argmax() == pays.index("ITA") and Wm[d].argmax() == pays.index("FRA")
a, b, k = np.array([2, 5, 7.]), np.array([3, 1, 4.]), np.array([[0, 2, 3], [4, 0, 5], [6, 7, 0.]]); egal(norm(a[:, None] * b * k), norm(b * k), 1e-12)   # proposition sur la gravité
# Corrigés
E = [(0, 1, 4), (1, 2, 6), (0, 3, 3), (3, 2, 5), (2, 4, 2)]; D = tous(res(5, E)); egal(D[0], [0, 4, 8, 3, 10]); egal(inv(D)[0], [0, 30/97, 15/97, 40/97, 12/97]); egal(inv(D)[0], [0, .309, .155, .412, .124])   # 1, 2
D = tous(res(5, [x for x in E if x[:2] != (0, 3)])); egal(D[0], [0, 4, 10, 15, 12]); egal(inv(D)[0], [0, .5, .2, .133, .167])
G = np.array([[0, 8, 2], [4, 0, 4], [6, 0, 0.]]); egal(norm(G), [[0, .8, .2], [.5, 0, .5], [1, 0, 0]]); egal(norm(G.T), [[0, .4, .6], [1, 0, 0], [1/3, 2/3, 0]])     # 3
egal(inv(D4b)[0], [0, .413, .344, .243]); egal((1 / D4b[0, 1:]).sum(), .2422, 6e-5)                                                                          # 4
S = F + F.T; assert abs(np.linalg.eigvals(norm(S)).imag).max() < 1e-9 and (abs(np.linalg.eigvals(np.roll(np.eye(3), 1, 1)).imag) > .5).sum() == 2             # 7
km = np.zeros(8); f = list(csv.DictReader(open("donnees/commerce/flux_2006.csv", encoding="utf8")))
for r in f:
    if r["origine"] == "DZA": km[pays.index(r["destination"])] = float(r["km"])
w = np.array([0 if j == d else pib[j] / km[j] for j in range(8)]); w /= w.sum(); ordre = [pays.index(k) for k in ("MAR", "TUN", "LBY", "MRT", "FRA", "ITA", "ESP")]
egal(100 * w[ordre], [1.1, .9, .8, 0, 35.3, 32.3, 29.6], .06); egal(100 * We[d, ordre], [2.0, .8, .1, .1, 23.9, 46.4, 26.6], .06); egal([100 * w[1:5].sum(), 100 * We[d, 1:5].sum()], [2.8, 3.0], .06)   # 8
print("Tous les nombres du chapitre 5 et de ses corrigés sont confirmés.")
