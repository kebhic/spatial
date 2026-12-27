"""Recalcule les nombres du chapitre 8 d'ECO4 et de ses corrigés.   python volumes/ECO4/code/08-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("08.py")))
ZOOM, MARCHE, MAILLE, KPP, TAI, RAC, TIERS, ETO, BES, X, W, damier, anneaux = (g[q] for q in "ZOOM MARCHE MAILLE KPP TAI RAC TIERS ETO BES X W damier anneaux".split()); h = np.random.default_rng(15)
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# À la main et exercice 2
for y, z in (([5, 1, 3, 3], [7 / 3, 11 / 3, 3, 3]), ([6, 3, 0], [1.5, 3, 4.5]), ([1, 1, 7], [4, 4, 1])): y = np.array(y, float); n = len(y); v = (y.sum() - y) / (n - 1); egal(v, z, 1e-9); egal(v - v.mean(), -(y - y.mean()) / (n - 1), 1e-9)
n = 100000; r = .5; e, m = 1., 0.; c = (e + r * m) / (1 - r * r); egal([c, r * c, (r * c) ** 2], [4 / 3, 2 / 3, .44])
# Propositions : borne n/h, carte complète, étoile
for V, k in ((np.roll(np.eye(60), 1, 1) / 2 + np.roll(np.eye(60), -1, 1) / 2, 2), (anneaux(200, 5), 10), (anneaux(200, 40), 80)):
    n = len(V); egal(np.sum(V * V.T), n / k, 1e-9)
    for r in (-.5, .3, .5, .8): A = V @ np.linalg.inv(np.eye(n) - r * V); assert np.sum(A * A.T) + np.sum(A * A) - 2 * np.trace(A) ** 2 / n <= 2 / (1 - abs(r)) ** 2 * n / k + 1e-9
V = (np.ones((48, 48)) - np.eye(48)) / 47; M = np.eye(48) - X @ np.linalg.solve(X.T @ X, X.T); egal(M @ V, -M / 47, 1e-12)
# Tableaux
egal([v[1] for v in ZOOM.values()], [.349, .313, .307, .306, .306], 6e-4); egal([v[3] for v in ZOOM.values()], [8, 10, 11, 11, 11], .51); egal([v[1] for v in MARCHE.values()], [.349, .188, .098, .050, .032], 6e-4); egal([v[3] for v in MARCHE.values()], [8, 28, 105, 405, 976], .51); assert [v[0] for v in ZOOM.values()] == [v[0] for v in MARCHE.values()] == [16, 64, 256, 1024, 2500]; q = ZOOM[20]; egal(q[1] / q[2], 16, .6)
egal([v[1] for v in MAILLE.values()], [.10, .53, .78, .87]); assert [v[0] for v in MAILLE.values()] == [16, 64, 256, 625]
for k, z in ((2, [.10, .47, .11, 0, .15]), (4, [.13, .45, .15, 0, .38]), (8, [.17, .38, .23, 0, .47]), (16, [.23, .23, .43, 3, .47]), (24, [.28, -.01, .69, 15, .49]), (40, [.34, -.99, 0, 79, -.44]), (47, [.35, -.99, 0, 100, -.99])): q = KPP[k]; egal([1 / math.sqrt(q["iS"] + q["iC"]), q["med"], q["dis"], q["vrai"]], z[:3] + z[4:]); egal(q["bord"], z[3], .51)
for D, z in ((TAI, {100: [.472, .095, 92], 400: [.494, .047, 95], 1600: [.499, .023, 95]}), (RAC, {200: [.456, .108, 89], 800: [.482, .072, 93]}), (TIERS, {50: [.098, .445, 65], 200: [.252, .342, 74], 800: [.224, .376, 74]})):
    for n, v in z.items(): egal([D[n]["moy"], D[n]["dis"]], v[:2], 6e-4); egal(D[n]["cov"], v[2], .51)
for n, z in ((50, [.103, .191, .21, 40]), (200, [.053, .161, .04, 0]), (800, [.026, .153, -.02, 0])): q = ETO[n]; egal([q["th"], q["dis"]], z[:2], 6e-4); egal(q["moy"], z[2]); egal(q["cov"], z[3], .51)
egal([BES["industrie"][0], BES["industrie"][2]], [.14, .024]); egal([BES["industrie"][1][.1], BES["PME"][1][.1]], [336, 558], .51)
# Corrigés 4, 5, 6, 7
egal([.17 / 2, 48 * (.17 / .05) ** 2 / 100], [.09, 5.55]); m = lambda R, m: R * m / (m - 1); egal([m(10, 10), m(10, 100), m(100, 10)], [11.1, 10.1, 111.1], .06); V = np.kron(np.eye(10), (np.ones((10, 10)) - np.eye(10)) / 9); egal(np.sum(V * V.T), m(10, 10), 1e-9)
egal([math.sqrt(.2 + .8 / n) for n in (10, 100, 10000)] + [math.sqrt(.2)], [.53, .46, .45, .45]); egal([r * r / (1 - r * r) ** 2 for r in (.5, .8)], [.44, 4.94])
print("Tous les nombres du chapitre 8 d'ECO4 et de ses corrigés sont confirmés.")
