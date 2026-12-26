"""Recalcule les nombres du chapitre 1 d'ECO4 et de ses corrigés.   python volumes/ECO4/code/01-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("01.py")))
W, X, om, ETU, TAILLE, VOIS, ECHO, nom, C, limite, mco, corrige, groupe = (g[q] for q in "W X om ETU TAILLE VOIS ECHO nom C limite mco corrige groupe".split()); I = np.eye(48)
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# Le lac
egal(g["LAC"], [4 / 3, 40 / 9, 9, .8, .5 + 12 / 121], 1e-9); egal(g["A4"][0], [1 / 3, 2 / 3, 1 / 3, 2 / 3], 1e-9); egal([g["b4"], g["b4"] / (1 - g["LAC"][4])], [.97, 2.41])
h = np.random.default_rng(3); L = g["L4"]; K = 200000; Z = np.linalg.solve(np.eye(4) - .5 * L, g["x4"][:, None] + h.normal(size=(4, K))); V = L @ Z; x = np.repeat(g["x4"][:, None], K, 1); F = np.array([[np.sum(V * V), np.sum(V * x)], [np.sum(V * x), np.sum(x * x)]]); egal(np.linalg.solve(F, [np.sum(V * Z), np.sum(x * Z)]), [.599, .967], .004)
# Propositions 1 à 5, sur la carte des wilayas
r, s2, b = .4, .7, np.array([1, -.5, .8]); A = W @ np.linalg.inv(I - r * W); M = I - X @ np.linalg.solve(X.T @ X, X.T); e = math.sqrt(s2) * h.normal(size=(48, 100000)); y = np.linalg.solve(I - r * W, (X @ b)[:, None] + e); v = M @ W @ y; c, se, bb, e0, e1 = mco(W, X, y)
egal(c - r, (v * e).sum(0) / (v * v).sum(0), 1e-9); p, _, (E, S, B) = limite(W, X, b, r, s2); egal([(v * e).sum(0).mean() / E, (v * v).sum(0).mean() / (S + B)], [1, 1], .03); egal(bb, b[:, None] + np.linalg.solve(X.T @ X, X.T @ (e - (c - r) * (W @ y))), 1e-8)
for q in (-.9, -.5, -.1, .1, .5, .9): t = (om / (1 - q * om)).sum(); assert t * q > 0; egal(t, q * (om ** 2 / (1 - q * om)).sum(), 1e-9)
L48 = lambda q, a, z: np.log(1 - q * om).sum() - 24 * math.log(((a - q * z) ** 2).sum()); rc = corrige(e0[:, :50], e1[:, :50], om); t = np.arange(-.99, .99, .001)
for j in range(50): assert abs(t[np.argmax([L48(q, e0[:, j], e1[:, j]) for q in t])] - rc[j]) < 2e-3
for d in (3, 10): U = (np.ones((d + 1, d + 1)) - np.eye(d + 1)) / d; k = np.trace(U @ np.linalg.inv(np.eye(d + 1) - .5 * U)) / (d + 1); assert 0 < k <= 1 / d; egal(k, .5 / (.5 * (d + .5)), 1e-9)
# Application
i, j = nom.index("Guelma"), nom.index("Laghouat"); assert i == np.argmax(ECHO) and j == np.argmin(ECHO); egal([ECHO[i], ECHO[j], ECHO.mean()], [.19, .09, .14]); assert C[i].sum() == 6 and C[j].sum() == 4; n = C.sum(1); egal([np.corrcoef(ECHO, 1 / n)[0, 1], np.corrcoef(ECHO, W @ (1 / n))[0, 1]], [.01, .96])
for q, z in (("PME", [.42, .25, -.36, -.40, -.61, -.54, .30, .26, .37]), ("industrie", [.75, .52, -.52, -.63, -2.05, -1.32, .67, .64, .40]), ("eau", [.67, .41, .04, .04, .13, .07, .59, .52, .07])): e = ETU[q]; egal([e[k] for k in ("mco", "ml", "b", "bc", "tot", "totc", "prevu", "sim", "part")], z)
e = ETU["industrie"]; egal(100 * (e["tot"] / e["totc"] - 1), 55, .6); egal([100 * (1 - math.exp(e[k] / 10)) for k in ("tot", "totc")], [18.6, 12.4], .06)
for n, z in ((49, [.63, .66, .17, .46]), (225, [.67, .68, .08, .49]), (625, [.68, .68, .04, .50]), (1521, [.68, .68, .03, .50])): q = TAILLE[n]; egal([q[0], q[3], q[1], q[4]], z)
egal([TAILLE[n][2] for n in (49, 225, 625, 1521)], [79, 34, 2, 0], .51); egal([[a for a, _ in VOIS[d]] for d in (1, 5, 20, 100)], [[.80, .67, .69], [.76, .63, .60], [.75, .63, .54], [.75, .63, .51]]); assert all(abs(a - b) < .012 for q in VOIS.values() for a, b in q)
# Corrigés 1, 3, 4, 5, 6, 7
q = 48 / 241; egal([.5 + q, 1 - q / 3, (1 - q / 3) / (.5 - q)], [.70, .93, 3.10]); egal([-.36 / .58, -.40 / .75, 100 * (math.exp(-.061) - 1), 100 * (math.exp(-.054) - 1), 100 * (.42 / .25 - 1), 100 * (.61 / .54 - 1)], [-.62, -.53, -5.9, -5.3, 68, 13], .06)
egal([1 / 1.5 - 1 / .5, 1 / 1.5 ** 2 + 4], [-4 / 3, 40 / 9], 1e-9); egal([groupe(1), groupe(10 ** 6)], [.8, .75], 1e-5); egal([groupe(1, q) for q in (.2, .7)], [2 * q / (1 + q * q) for q in (.2, .7)], 1e-9); egal([.5 / 8, .5 / 2], [.06, .25])
y = np.log(1000 * g["Y"]["industrie"] / g["pop"]); w = y - e["ml"] * W @ y; b = np.linalg.lstsq(X, w, rcond=None)[0]; s = ((w - X @ b) ** 2).mean(); q = limite(W, np.column_stack([X, W @ X[:, 1:]]), np.r_[b, 0, 0], e["ml"], s)[0]; egal([q, q - e["ml"], e["prevu"] - e["ml"]], [.74, .21, .15])
print("Tous les nombres du chapitre 1 d'ECO4 et de ses corrigés sont confirmés.")
