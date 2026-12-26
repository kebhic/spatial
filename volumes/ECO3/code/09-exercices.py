"""Recalcule les nombres du chapitre 9 d'ECO3 et de ses corrigés.   python volumes/ECO3/code/09-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("09.py")))
ZONE, RES, VRAI, ECART, FAMILLE, W, nom, x3, M3 = (g[q] for q in "ZONE RES VRAI ECART FAMILLE W nom x3 M3".split())
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
for y in ZONE.values(): egal(y, [3, 9, 15], 1e-9)
# Propositions : non-identification si W2 = aI + bW ; vraisemblances emboîtées ; rang de I, W, W2 sur la vraie carte
m = 5; J = np.ones((m, m)); Q = (J - np.eye(m)) / (m - 1); egal(Q @ Q, np.eye(m) / (m - 1) + (m - 2) / (m - 1) * Q, 1e-12); p, q = 1.3, .7; I = np.eye(m); i = np.linalg.inv
for r in (-.4, .3, .8): Z = (I - r * Q) @ (p * I + q * Q); t = Z[0, 1] * (m - 1); b = Z[0, 0]; egal(i(I - r * Q) @ (b * I + t * Q), p * I + q * Q, 1e-12)
assert np.linalg.matrix_rank(np.array([np.eye(48).ravel(), W.ravel(), (W @ W).ravel()])) == 3
for n in ("pme", "ind"):
    for a, A in FAMILLE.items():
        for b, B in FAMILLE.items():
            if all(u <= v for u, v in zip(A, B)): assert RES[n, a]["L"] <= RES[n, b]["L"] + 1e-6
# Application
S, K = lambda c, n="pme": [RES[n, m][c] for m in FAMILLE], list(FAMILLE); G = RES["pme", "GNS"]; egal([G["r"], G["l"], *G["zr"], *G["zl"], *G["zT"]], [.14, -.50, -1, .70, -1.22, .62, -1.26, -.72])
egal(S("aic"), [35.7, 21.2, 36.1, 37.6, 21.4, 21.0, 29.5, 22.9], .051); egal(S("aicc"), [36.7, 23.2, 37.5, 39.1, 24.2, 23.8, 31.5, 26.6], .051); egal(S("eqm"), [42, 35, 44, 51, 37, 38, 39, 39], .55); egal(S("eqm", "ind"), [76, 66, 63, 67, 62, 62, 63, 64], .55); assert min(S("eqm")) == RES["pme", "SLX"]["eqm"] and min(S("eqm", "ind")) == RES["ind", "SDM"]["eqm"]
egal([[VRAI[n, m][3] for n in (48, 484)] for m in ("SLX", "SAR", "SDM", "SDEM", "SAC", "GNS")], [[.26, .14], [.31, .17], [.32, .19], [.26, .25], [.40, .18], [.31, .11]]); assert VRAI[48, "choix"][7] < 1; egal(VRAI[484, "choix"][7], 59, .51)
egal([np.median(ECART)] + [ECART[nom.index(w)] for w in ("Djelfa", "Adrar", "Guelma")], [1.31, 1.09, 2.12, 1.81]); o = [K.index(m) for m in ("SLX", "SDEM", "SDM", "GNS", "SAR", "SAC", "SEM")]; w, v = 100 * RES["pme", "poids"], 100 * RES["ind", "poids"]; egal(w[o], [39, 30, 23, 7, 0, 1, 0], .51); egal(v[o], [17, 22, 30, 8, 14, 7, 2], .51); egal([RES["pme", "moyen"], RES["ind", "moyen"]], [-.85, -1.49])
# Corrigés 1, 3, 4, 7
egal([1.5 / .5, 1 / .5], [3, 2], 1e-9); egal([21.2 + 84 / 41, 22.9 + 144 / 39], [23.2, 26.6], .051); egal(math.exp(1.7), 5.5, .03); egal((-4.2 + 4.8) / .2, 3, 1e-9); egal(np.linalg.solve(np.eye(3) - .8 * M3, 6 * x3 - 4.2 * M3 @ x3), [3, 9, 15], 1e-9)
X, R = [K.index(m) for m in ("SLX", "SDM", "SDEM", "GNS")], [K.index(m) for m in ("SAR", "SDM", "SAC", "GNS")]; egal([w[X].sum(), v[X].sum(), w[R].sum(), v[R].sum()], [99, 77, 31, 59], .8)
print("Tous les nombres du chapitre 9 d'ECO3 et de ses corrigés sont confirmés.")
