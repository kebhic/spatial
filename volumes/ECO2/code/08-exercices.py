"""Recalcule les nombres du chapitre 8 et de ses corrigés.   python volumes/ECO2/code/08-exercices.py      Moins d'une minute."""
import contextlib, io, runpy
from itertools import permutations
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("08.py")))
moran, W1, W2, y4, A, noms, RES, SIM = (g[k] for k in ("moran", "W1", "W2", "y4", "A", "noms", "RES", "SIM")); K = noms.index
def egal(a, b, tol=6e-4): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# Texte : quatre villes et propositions
z = y4 - 6; egal(W1 @ z, [-2, -1, 1, 2]); egal(W2 @ z, -z / 3); egal([moran(W1, y4), moran(W2, y4)], [.5, -1/3]); h = np.random.default_rng(80)
for m in (5, 48): egal(moran((np.ones((m, m)) - np.eye(m)) / (m - 1), h.normal(size=m)), -1 / (m - 1), 1e-9)
y = h.normal(size=48); egal(moran(.3 * A[0] + .7 * A[5], y), .3 * moran(A[0], y) + .7 * moran(A[5], y), 1e-12); egal(1 - .95 ** 14, .51, 5e-3)
# Texte : quatorze matrices
a, u = RES["analphabetisme"], RES["urbanisation"]; assert len(A) == 14 and (A.sum(2).round(9) == 1).all() and (a["p"] < .05).sum() == 12 and (u["p"] < .05).sum() == 0
assert {noms[k] for k in np.flatnonzero(a["p"] >= .05)} == {"Contiguïté, ordres 1 et 2", "Seuil de 722 km"}; egal([a["p"][1], a["p"][0], a["I"][0]], [.053, .001, .265]); lien = (A > 0).sum((1, 2)) / 48; egal([lien[1], lien[8]], [13, 37], .5)
egal([a["p"].min(), a["pc"]], [.0005, .0025], 6e-5); egal([u["p"].min(), u["pc"]], [.170, .48], 6e-4); egal([a["faux"], u["faux"]], .186, 6e-4)
for t, r, e, l in (("Contiguïté", .490, 1.96, -146.68), ("3 plus proches", .457, 1.84, -145.85), ("4 plus proches", .480, 1.92, -146.53), ("10 plus proches", .386, 1.63, -149.26), ("Distance inverse", .604, 2.53, -149.20), ("Distance inverse, carré", .632, 2.72, -147.09), ("4 plus proches, route", .388, 1.63, -148.01), ("Seuil de 722 km", -.277, .78, -149.92)):
    egal(a["rho"][K(t)], r); egal([a["eff"][K(t)], a["L"][K(t)]], [e, l], 6e-3)
s = np.delete(a["eff"], K("Seuil de 722 km")); egal([s.min(), s.max()], [1.6, 2.7], .05); egal([1 / (1 - c) for c in a["ic"]], [1.2, 4.6], .05); egal(a["poids"] @ a["eff"], 2.04, 6e-3)
egal([SIM[.3][0], SIM[.6][0]], [.22, .57], 6e-3); egal([SIM[.3][1][0], SIM[.3][1][3], SIM[.6][1][0], SIM[.6][1][3], SIM[.6][1][8]], [.21, .16, .51, .43, .10], 6e-3); egal(1 / 14, .07, 5e-3)
# Corrigés
v = np.array([2, 10, 4, 8.]); egal(W1 @ (v - 6), [4, -3, 3, -2]); egal([moran(W1, v), moran(W2, v)], [-.95, -1/3])                       # 1
egal([1 - .95 ** 5, 1 - .95 ** 20], [.226, .642]); egal(moran(.4 * W1 + .6 * W2, y4), 0, 1e-9)                                          # 2, 4
I = [moran(W1, np.array(q)) for q in permutations(y4)]; assert sum(i >= .5 - 1e-9 for i in I) == 2; egal(2 / 24, .083); assert min(sum(abs(i - j) < 1e-9 for j in I) for i in I) >= 2     # 5
e = np.exp(-145.85 + 146.68); egal([e, e / (1 + e)], [2.29, .70], 6e-3)                                                                  # 6
N = np.array([[(abs(i - j) in (1, 11)) / 2 for j in range(12)] for i in range(12)]); w = np.linalg.eigvalsh(N)
for _ in range(200): assert w[0] - 1e-9 <= moran(N, h.normal(size=12)) <= w[-1] + 1e-9                                                   # 7
print("Tous les nombres du chapitre 8 et de ses corrigés sont confirmés.")
