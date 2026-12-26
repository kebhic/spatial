"""Recalcule les nombres du chapitre 2 et de ses corrigés.   python volumes/ECO1/code/02-exercices.py"""
import contextlib, csv, io, itertools, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).parent
with contextlib.redirect_stdout(io.StringIO()): g, g1 = (runpy.run_path(str(ICI / f)) for f in ("02.py", "01.py"))
y, u, D, W, ou, NZ, I, R, mco, REG, SIM, S, PERM, y6, W6, e6, z6, code = (g[k] for k in ("y", "u", "D", "W", "ou", "NZ", "moran", "R", "mco", "REG", "SIM", "S", "PERM", "y6", "W6", "e6", "z6", "code"))
def egal(a, b, tol=6e-4): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
n = 48
# Six villes
egal(z6, [-4, -2, -3, 3, 2, 4]); egal(W6 @ z6, [-2, -3.5, .5, -.5, 3.5, 2]); egal(z6 @ W6 @ z6, 27); egal(z6 @ z6, 58); egal(W6 @ e6, [1, -.5, .5, -.5, .5, -1]); egal(I(W6, e6), -.75); egal([27 / 58, 54 / 58], [.47, .93], 5e-3)
# Proposition des deux mondes, par simulation
h = np.random.default_rng(10); N = 200000; Dn = D[::6]; A = 1 + Dn @ h.normal(0, 1.2, (3, N)) + h.normal(size=(8, N)); O = 1.44 * Dn @ Dn.T + np.eye(8); egal(np.cov(A), O, .03); egal(A.mean(1), 1, .02)
# Application : zones et mélanges
egal(g["by"], [22.0, 27.8, 19.4], .05); egal(g["part"], .315); egal(100 * g["part"], 32, .5); F = g["part"] / 2 / ((1 - g["part"]) / 45); egal(F, 10.3, .06); egal(g["p_fisher"](F, 2, 45), .0002, 5e-5)
nom, e = g1["nom"], g["e"]; [egal(e[nom.index(w)], v, .05) for w, v in (("Relizane", 9.4), ("Mostaganem", 8.9), ("Aïn Defla", 6.2), ("Mascara", 5.7), ("Alger", -10.4), ("Blida", -6.5))]
vois = lambda a, b: W[nom.index(a), nom.index(b)] > 0; assert vois("Alger", "Blida") and vois("Relizane", "Mostaganem") and vois("Relizane", "Mascara")
egal([PERM["Iy"], PERM["Ie"], PERM["partout"][0], PERM["zones"][0]], [.265, .188, -.021, .068], 1e-3); egal([PERM["partout"][1], PERM["zones"][1], PERM["reste"]], [.002, .010, .008], 6e-4)
# Régimes
b = [REG[z][1] for z in NZ]; s = [REG[z][3] for z in NZ]; egal(b, [-.281, .138, -.108]); egal(s, [.039, .176, .082]); Q = np.array([((u[o] - u[o].mean()) ** 2).sum() for o in ou]); w = Q / Q.sum(); egal(w, [.63, .06, .31], 5e-3); egal([w @ b, R[1][0][3]], -.202)
egal([(k - t * v, k + t * v) for k, v, t in zip(b, s, (2.069, 2.179, 2.365))], [(-.36, -.20), (-.25, .52), (-.30, .09)], 6e-3); hp = u[ou[1]]; egal([hp.min(), hp.max()], [53, 75], .5)
egal([g["F1"], g["F2"], g["LM"], g["I2"]], [11.6, 4.8, 2.76, .204], .04); egal(g["p_fisher"](g["F2"], 2, 42), .013); egal([g["p_fisher"](2.59, 4, 42), g["p_fisher"](3.22, 2, 42), g["p_fisher"](3.20, 2, 45)], .05, 3e-4); egal((g["I2"] - g["m"]) / g["s"], 2.84, 6e-3)
l, bs, ss = g1["erreurs_spatiales"](g["X2"], y, W); egal([bs[3], ss[3]], [-.263, .042], 1e-3)
# Quatre mondes, règle de l'atelier, frontière choisie après coup
egal(list(SIM.values()), [(6, 5, 7), (97, 29, 95), (53, 100, 6), (92, 100, 74)], .55); M = np.eye(n) - D @ np.linalg.inv(D.T @ D) @ D.T; G = lambda r: np.linalg.inv(np.eye(n) - r * W)
def indice(q): E = M @ q; return (E * (W @ E)).sum(0) / (E * E).sum(0)
a, c = indice(G(.7) @ h.normal(size=(n, 20000))), indice((D @ np.array([-.6, 1.4, -.6]))[:, None] + h.normal(size=(n, 20000))); egal(((a > .1).mean() + (c <= .1).mean()) / 2, .94, .01)
lat = {r["code"]: float(r["lat_ville"]) for r in csv.DictReader(open("donnees/algerie/points_48.csv", encoding="utf8"))}; o = np.argsort([lat[c] for c in code]); k = np.arange(5, 44)
for q, vrai in ((h.normal(size=(n, 40000)), (.05, .37)), (G(.5) @ h.normal(size=(n, 40000)), (.21, .66))):
    Z = q[o] - q.mean(0); T = (Z ** 2).sum(0); E = Z.cumsum(0)[k - 1] ** 2 * (1 / k + 1 / (n - k))[:, None]; F = E / ((T - E) / 46); egal([(F[19] > 4.052).mean(), (F.max(0) > 4.052).mean()], vrai, .011)
# Corrigés
v = np.array([2, 4, 6, 8, 10, 12.]); z = v - 7; r = v - np.repeat([4, 10], 3); egal([z @ z, z @ W6 @ z, 54 / 70, I(W6, r)], [70, 50, .77, -.25], 2e-3)                          # 1
egal(.315 / 2 / (.685 / 45), 10.3, .06)                                                                                                                            # 3
X = np.column_stack([[1] * 3 + [0] * 3, [0] * 3 + [1] * 3]).astype(float); M6 = np.eye(6) - X @ np.linalg.inv(X.T @ X) @ X.T; egal(np.trace(M6 @ W6) / 4, -.4167); egal(np.trace(M @ W) / 45, -.046)  # 4
seuil = I(W6, z6) - 1e-9; assert sum(I(W6, np.array(q) - 7) >= seuil for q in itertools.permutations(y6)) == 60; assert sum(I(W6, np.array(a + c) - 7) >= seuil for a in itertools.permutations(y6[:3]) for c in itertools.permutations(y6[3:])) == 30     # 5
egal([(R[2][2][o] ** 2).sum() for o in ou], [198.3, 195.1, 130.1], .06); egal(S, [1100.4, 642.8, 523.6], .05); egal([(1100.4 - 523.6) / 4, 523.6 / 42], [144.2, 12.47], .01)    # 6, 7
print("Tous les nombres du chapitre 2 et de ses corrigés sont confirmés.")
