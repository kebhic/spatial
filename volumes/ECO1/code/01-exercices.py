"""Recalcule les nombres du chapitre 1 et de ses corrigés.   python volumes/ECO1/code/01-exercices.py"""
import contextlib, io, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("01.py")))
mco, mr, X5, y5, x5, W5, z5, W, RES, SIM, SEUL, nom, u = (g[k] for k in ("mco", "moran_residus", "X5", "y5", "x5", "W5", "z5", "W", "RES", "SIM", "SEUL", "nom", "u"))
def egal(a, b, tol=6e-4): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
I = lambda W, e: e @ W @ e / (e @ e)
# Texte : cinq villes
b, s, e, _ = mco(X5, y5); egal(b, [10, 2]); egal(e, [2, 1, 0, -1, -2]); egal(W5 @ e, [1, 1, 0, -1, -1]); egal([I(W5, e), I(W5, z5)], [.6, -6 / 26]); egal(-6 / 26, -.23, 5e-3)
# Texte : propositions, par simulation
h = np.random.default_rng(10); n = 48; X = np.column_stack([np.ones(n), h.normal(size=n)]); M = np.eye(n) - X @ np.linalg.inv(X.T @ X) @ X.T
U = h.normal(size=(n, 100000)); E = M @ U; egal(((E * (W @ E)).sum(0) / (E * E).sum(0)).mean(), np.trace(M @ W) / (n - 2), 2e-3)
G = np.linalg.inv(np.eye(n) - .6 * W); O = G @ G.T; A = np.linalg.inv(X.T @ X) @ X.T; B = A @ (G @ U); egal(B.mean(1), 0, .03); V = A @ O @ A.T; egal(np.cov(B) / V[0, 0], V / V[0, 0], .02)
egal([48 / 5.7, 1 / .1], [8.4, 10], .05)
# Texte : l'application
for k, r2, i, m, z, p in (("moyenne seule", 0, .265, -.021, 3.17, .0008), ("urbanisation", .25, .302, -.023, 3.61, .0002), ("urbanisation et zones", .56, .196, -.047, 2.79, .0027)):
    r = RES[k]; egal([r[3], r[4][2]], [r2, z], 6e-3); egal(r[4][:2], [i, m]); egal(r[4][3], p, 6e-5)
r = RES["urbanisation"]; egal(r[0], [35.9, -.196], .05); egal([r[0][1], r[1][1]], [-.1956, .0501], 6e-5); egal(r[0][1] / r[1][1], -3.9, .05); assert [nom[i] for i in np.argsort(-r[2])[:5]] == ["Djelfa", "Khenchela", "Tissemsilt", "Tiaret", "El Bayadh"] and {nom[i] for i in np.argsort(r[2])[:4]} == {"Illizi", "Béchar", "Boumerdès", "Alger"}; egal(r[2].max(), 13.2, .05)
l, b, s = RES["spatial, urbanisation"]; egal([b[1], s[1]], [-.181, .044]); zu = u - u.mean(); egal(I(W, zu), .047)
egal([SIM[.5][0], SIM[.7][0], SIM[.9][0]], [.09, .19, .45], 5e-3); egal(SIM[.5][1], 15, .5); assert abs(SEUL - .05) < .01
# Corrigés
W4 = np.array([[0, 1, 0, 0], [.5, 0, .5, 0], [0, .5, 0, .5], [0, 0, 1, 0]]); b, _, e, _ = mco(np.column_stack([np.ones(4), [1, 2, 2, 1]]), np.array([7, 9, 11, 5.])); egal(b, [2, 4]); egal(e, [1, -1, 1, -1]); egal(I(W4, e), -1)   # 1
ne = lambda n, r: n / (1 + (n - 1) * r); egal([ne(48, .1), ne(1541, .1), ne(48, .01), ne(1541, .01)], [8.4, 9.9, 32.7, 94.0], .05)                                    # 3
d = x5 - 2; egal(W5 @ d, [1, -.5, 1, -.5, 1]); egal([d @ W5 @ d, mr(X5, e5 := np.array([2, 1, 0, -1, -2.]), W5)[1]], [-3, -.083])                                       # 4
egal([-.1956 - 2.013 * .0501, -.1956 + 2.013 * .0501, -.1956 - 2.013 * .1002, -.1956 + 2.013 * .1002], [-.296, -.095, -.397, .006])                                      # 5
r = .3; O = (1 - r) * np.eye(n) + r; V = A @ O @ A.T; egal(V[1, 1], (1 - r) * np.linalg.inv(X.T @ X)[1, 1], 1e-9); egal(np.trace(M @ O) / (n - 2), 1 - r, 1e-9)             # 7
egal(RES["urbanisation et zones"][0][1], -.202)                                                                                                                        # 8
print("Tous les nombres du chapitre 1 et de ses corrigés sont confirmés.")
