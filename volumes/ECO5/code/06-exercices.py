"""Recalcule les nombres du chapitre 6 d'ECO5 et de ses corrigés.   python volumes/ECO5/code/06-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("06.py")))
tests, HET, VAL, JX, FAC, KAP, KAC, ETU, LIS, VAR, RET, CAR, TRI, UNE, DEM, W, X, XL, Y, nom, pop, JUM = (g[q] for q in "tests HET VAL JX FAC KAP KAC ETU LIS VAR RET CAR TRI UNE DEM W X XL Y nom pop JUM".split()); N = 48; h = np.random.default_rng(65)
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# À la main et propositions
b, k, d = tests(np.array([1., -1, 3, -3])[:, None], np.array([0., 0, 1, 1])); egal([b[0], k[0]], [1.28, 4], 1e-9); b, k, d = tests(np.array([2., -2, 1, -1, 1, -1])[:, None], np.array([1., 1, 0, 0, 0, 0])); egal([b[0], k[0]], [1.5, 6], 1e-9)
E = h.normal(size=(N, 50)) ** 3; b, k, d = tests(E, np.log(pop)); v = ((E * E / (E * E).mean(0) - 1) ** 2).mean(0); egal(k, b * 2 / v, 1e-9); egal(JUM[.9], [5.26, 1.05, 20], .01); egal(JUM[0], [1, 2, 2], 1e-9)
n = 4000; r = .9; Z = h.normal(size=(n, 2)) @ np.linalg.cholesky([[1, r], [r, 1]]).T; V = np.linalg.inv(np.cov(Z.T)); egal([V[0, 0], V.sum(), V[0, 0] + V[1, 1] - 2 * V[0, 1]], JUM[.9], 1.2)
x = X[:, 2] - X[:, 2].mean(); w = W @ x; egal(np.polyfit(x, w, 1)[0], x @ w / (x @ x), 1e-9); egal(np.corrcoef(x, w)[0, 1], x @ w / (x @ x) * x.std() / w.std(), 1e-9)
j = 2; Q = np.linalg.inv(XL.T @ XL); egal(Q[j, j], FAC[j - 1] / (N * XL[:, j].var()), 1e-9)
# Tableaux
m = "et leurs voisines"; egal([HET[q, m, z][i] for z, i in (("population (log)", 2), ("population (log)", 3), ("White (carrés, produit)", 3)) for q in Y], [.001, .90, .004, .019, .91, .009, .35, .46, .030], 6e-3); egal([HET["PME", m, "population (log)"][2], HET["eau", m, "population (log)"][2], HET["PME", m, "population (log)"][3], HET["eau", m, "population (log)"][3]], [.001, .004, .019, .009], 6e-4)
egal([UNE[q]["Illizi"] for q in ("PME", "eau")], [.50, .68]); assert UNE["PME"]["Illizi"] == max(UNE["PME"].values()) and sum(v > .05 for v in UNE["eau"].values()) == 1; egal(DEM["PME"] + DEM["eau"], [4.0, 3.4, 1.9, .06, 1.3, 1.0, .9, .46], .06); assert (pop > pop[nom.index("Illizi")]).sum() == 46
egal([abs(CAR["PME"][nom.index("Tipaza")]), abs(CAR["PME"][nom.index("Illizi")]), abs(CAR["eau"][nom.index("Illizi")]), abs(CAR["eau"][nom.index("Djelfa")])], [3.5, 2.7, 2.9, 2.4], .06)
egal([JX[k][i] for i in (0, 1) for k in ("urbanisation", "analphabétisme")], [.05, .26, .10, .47]); egal(FAC, [1.4, 1.8, 1.1, 1.4], .06); egal([KAP, KAC], [40, 2.3], .5); egal(math.sqrt(1.8), 1.3, .05)
egal([ETU[q][k] for q in Y for k in ("b", "sb", "th", "st", "tot", "sT", "hT")], [-.32, .10, -.54, .16, -.86, .14, .15, -.69, .17, -.68, .27, -1.38, .24, .26, .15, .16, -.33, .26, -.18, .23, .28]); egal(ETU["PME"]["cor"], -.49)
egal([[v[0], v[1], v[2], v[3]] for v in VAL.values()], [[4, 5, 5, 5], [12, 6, 5, 5], [6, 7, 8, 73], [10, 12, 18, 98], [87, 85, 71, 11], [44, 37, 55, 10]], .56)
r = RET["même taille"]; egal([r[1], r[3], r[4]], [95, 16, 72], .51); egal([r[6], ETU["industrie"]["tot"]], [-.89, -1.38]); egal([VAR[p][0] for p in (1, 2, 4, 6, 10)], [1.7, 1.8, 2.3, 3.0, 5.4], .06); egal([VAR[p][3] for p in (1, 2, 4, 6, 10)], [.23, .25, .30, .36, .55]); egal([TRI["PME"][4], TRI["industrie"][4]], [.57, .55])
# Corrigés 3, 4, 5, 7
egal([1 / .25, math.sqrt(10)], [4, 3.2], .04); c = -.8 * .2 * .3; egal([c, .13 + 2 * c, .13 - 2 * c, .5 / math.sqrt(.13 + 2 * c), .2 / .3], [-.048, .034, .226, 2.7, .67], .012); egal([.6 * 1.4, 1 / (1 - .84 ** 2)], [.84, 3.4], .01); egal(np.linalg.inv([[1, .6], [.6, 1]]).sum(), 2 / 1.6, 1e-9)
print("Tous les nombres du chapitre 6 d'ECO5 et de ses corrigés sont confirmés.")
