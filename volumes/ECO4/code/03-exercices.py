"""Recalcule les nombres du chapitre 3 d'ECO4 et de ses corrigés (sauf les durées).   python volumes/ECO4/code/03-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("03.py")))
P48, PART, CAR, HAS, EFF, IND, PRIX, nom, W48, om, serie, C48 = (g[q] for q in "P48 PART CAR HAS EFF IND PRIX nom W48 om serie C48".split()); h = np.random.default_rng(9); W = W48.W.toarray()
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(g["t4"], [0, 2] * 4, 1e-9); egal(g["LAC"], [-.25, -.2812, -.2865, -.2874], 6e-5); egal(math.log(.75), -.2877, 6e-5)
i = nom.index("Bejaia"); P = W @ W; egal(P[i, i], .23); assert C48[i].sum() == 5
# Propositions : série, borne, symétrie, sondage, écho accumulé
for r in (.3, .9): egal(serie(r, np.array([np.trace(np.linalg.matrix_power(W, k)) for k in range(1, 300)])), np.log(1 - r * om).sum(), 1e-6)
for r in (.3, .6, .9):
    e = np.log(1 - r * om).sum()
    for m in (2, 5, 10, 20): q = serie(r, g["t48"][:m]) - e; assert 0 <= q <= 48 * r ** (m + 1) / ((m + 1) * (1 - r))
    egal(np.linalg.slogdet(W48.C.toarray() * -r + np.diag(W48.d))[1] - np.log(W48.d).sum(), e, 1e-9); assert np.linalg.eigvalsh(np.diag(W48.d) - r * C48).min() > 0
z = h.choice([-1., 1.], size=(48, 400000)); egal((z * (P @ z)).sum(0).mean(), np.trace(P), .02); t = np.linspace(0, .9, 2001); E = np.array([np.diag(W @ np.linalg.inv(np.eye(48) - r * W)) for r in t[::20]]); egal(np.trapezoid(E, t[::20], axis=0), PART[.9], 1e-3)
# Application
assert nom[np.argmax(PART[.9])] == "Guelma" and nom[np.argmin(PART[.9])] == "Laghouat"; egal([PART[.9].max(), PART[.9].min(), PART[.9].sum()], [.21, .09, 7.06])
for r, q in ((.2, [-.210, -.210, -.210, -.202, -.209, .001]), (.5, [-1.485, -1.452, -1.485, -1.379, -1.482, .027]), (.8, [-4.810, -4.217, -4.808, -4.342, -4.862, .186]), (.95, [-8.857, -6.371, -8.597, -7.501, -9.275, .552])): egal([P48[r][k] for k in ("exact", "s4", "s20", "ch", "mc", "se")], q, 6e-4); egal(P48[r]["lu"], P48[r]["exact"], 1e-9)
egal([IND[k] for k in IND], [.524, .574, .525, .538, .524], 6e-4)
for c, n, l, p in ((100, 233, -37.8, -.162), (50, 922, -141.5, -.154), (20, 5790, -849.0, -.147), (10, 23116, -3341.9, -.145)): q = CAR[c]; assert q["n"] == n; egal(q["0.9"], l, .06); egal(q["0.9"] / n, p, 6e-4)
assert CAR[20]["dét"] == 0 and 3e-17 < CAR[100]["dét"] < 5e-17 and 3e-62 < CAR[50]["dét"] < 4e-62; egal(PRIX[.9], -.1424, 6e-5); egal([CAR[100]["vp"], CAR[50]["vp"]], [CAR[100]["0.9"], CAR[50]["0.9"]], 1e-8)
Z = CAR[50]["Z"]; S = Z.C.toarray() / np.sqrt(np.outer(Z.d, Z.d)); w, U = np.linalg.eigh(S); p = -(U ** 2 @ np.log(1 - .9 * w)); egal(np.median(p), .1424, 1e-3); assert (p[Z.d < 4].mean() > p[Z.d == 4].mean()); bord = Z.d < 4; pres = ~bord & (Z.C.toarray()[:, bord].sum(1) > 0); egal([p[bord].mean(), p[pres].mean(), p[~bord & ~pres].mean()], [.18, .19, .14]); egal(578364 ** 2 / 1e9, 334, .6)
K = ("exact", "se", "hasard, 30 tirages", "série, 8 termes", "Chebyshev 2", "série, 2 termes", "sans déterminant")
for r, q in ((.3, [.294, .007, .294, .294, .292, .299, .427]), (.6, [.595, .006, .595, .595, .585, .630, .795]), (.9, [.901, .002, .901, .916, .892, .957, .990])): egal([EFF[r][k] for k in K], q, 7e-4)
q = EFF[.6]; egal((q["série, 2 termes"] - q["exact"]) / q["se"], 6.3, .1); egal([HAS[c][k] for c in (100, 50, 20, 10) for k in (1, 2)], [.8, 2.1, 1.2, .9, 3.1, .4, 6.4, .2], .06); egal(HAS[10][1] / HAS[100][1], 8, .3)
# Corrigés 1, 3, 4, 5, 7, 8
T = lambda r, m: -sum(r ** (2 * j) / j for j in range(1, m // 2 + 1)); egal([math.log(.36), T(.8, 2), T(.8, 4)], [-1.0217, -.64, -.8448], 6e-5); egal([T(.8, 12) - math.log(.36), T(.8, 14) - math.log(.36)], [.015, .008], 6e-4); egal([1 - T(.8, 4) / math.log(.36), 1 - T(.5, 4) / math.log(.75)], [.17, .02]); egal([(1 / 3 + 1 / 6) / 2, .405 / 4], [.25, .10])
b = lambda r, m: r ** (m + 1) / ((m + 1) * (1 - r)); assert [next(m for m in range(1, 500) if b(r, m) < .001) for r in (.5, .9, .95)] == [7, 50, 102]
for r in (.3, .8): D = np.array([[1, -r, 0], [-r, 2, -r], [0, -r, 1]]); egal([np.linalg.det(D), 1 * (2 - r * r) * (1 - r * r / (2 - r * r))], [2 - 2 * r * r] * 2, 1e-9)
x = q["exact"]; d = -x * g["tr"][1] - g["CubicSpline"](g["g"], g["LU"])(x, 1); egal([d / 935, 1 / q["se"] ** 2 / 32000, d * q["se"] ** 2, q["série, 2 termes"] - x], [1, 1, .029, .035], .01); assert 2 * (q["série, 2 termes"] - x) / q["se"] > 12
L = [(CAR[c]["n"], (4 - CAR[c]["Z"].d).sum(), CAR[c]["0.9"]) for c in (100, 50, 20, 10)]; egal([l[1] for l in L], [80, 182, 450, 918]); a, b = np.linalg.solve([l[:2] for l in L[:2]], [l[2] for l in L[:2]]); egal([a, b], [-.1418, -.0595], 6e-5); egal([a * l[0] + b * l[1] for l in L[2:]], [-847.6, -3331.7], .06); egal([100 * (1 - (a * l[0] + b * l[1]) / l[2]) for l in L[2:]], [.2, .3], .06)
print("Tous les nombres du chapitre 3 d'ECO4 et de ses corrigés sont confirmés.")
