"""Recalcule les nombres du chapitre 7 d'ECO7 et de ses corrigés.   python volumes/ECO7/code/07-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("07.py")))
tare, W4, F4, W, N, LI, SE, RES, DYN, MON, VAR, nom, ETU, moran, liens = (g[q] for q in "tare W4 F4 W N LI SE RES DYN MON VAR nom ETU moran liens".split()); h = np.random.default_rng(8)
def egal(a, b, tol=5.1e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
faux = lambda c, f: (lambda z: ((z * (z @ W4.T)).sum() / (z * z).sum(), z))(tare(np.outer(f, c)))
# À la main
q, z = faux([2, 2, 0, 0], F4); egal(q, .5); egal(z, [[-1, -1, 1, 1], [0, 0, 0, 0], [1, 1, -1, -1]]); egal(faux([2, 0, 2, 0], F4)[0], -1); egal(np.outer(F4, [2, 2, 0, 0]).mean(1), [1, 2, 3])
# Propositions
f, c = h.normal(size=9), h.normal(size=N); egal(tare(np.outer(f, c)), np.outer(f - f.mean(), c - c.mean()), 1e-9); egal(moran(tare(np.outer(f, c))[3]), moran(c), 1e-9)
S = np.roll(np.eye(12), 1, 0); S = (S + S.T) / 2; A = np.linalg.inv(np.eye(12) - .3 * S); egal((A.T @ np.ones(12) / 12) @ (A.T @ np.ones(12) / 12), 1 / 12 / .49, 1e-9); egal(1 / 16 / .7, VAR[256][0], .01); egal(VAR[256], [.09, .98], 6e-3)
z = h.normal(size=(15, 20)); 
for _ in range(500): z = z - z.mean(0); z = z / z.std(0); z = z - z.mean(1, keepdims=True)
r = np.corrcoef(z.T)[np.triu_indices(20, 1)]; egal(r.mean(), -1 / 19, 1e-6); egal(liens.__globals__["math"].sqrt(2 * 15 / 20 / 19) * r.sum(), -math.sqrt(15 * 20 / 38), 1e-5)
m, u = h.normal(size=N), h.normal(size=9); Y = m + np.outer(u, c); b = Y.mean(1); X = np.column_stack([np.ones(9), b]); B = np.linalg.lstsq(X, Y, rcond=None)[0]; egal(X @ B, Y, 1e-9); egal(B[1], c / c.mean(), 1e-6)
# Tableaux
egal(LI["PME"][0], [.97, .97, 146], .051); egal(LI["PME"][1], [-.01, .68, -1.9], .051); egal(LI["eau"][0], [.11, .31, 13.2], .051); egal(LI["eau"][1], [-.02, .32, -2.2], .051); egal([LI["PME"][1][:2], LI["eau"][1][:2]], [(-.01, .68), (-.02, .32)]); egal([math.sqrt(2 / math.pi / 19), math.sqrt(2 / math.pi / 11)], [.18, .24]); assert len(np.triu_indices(N, 1)[0]) == 1128
r = np.corrcoef(tare(ETU["PME"]).T)[np.triu_indices(N, 1)]; egal((r > 0).mean(), .5, .05)
b, i, p = SE["PME"]; egal([b[nom.index("Bouira")], b[nom.index("Naâma")], i], [1.42, .34, .22]); egal(p, .6, .3); b, i, p = SE["eau"]; egal([b.min(), b.max()], [-1.1, 3.0], .051); egal(i, -.04)
egal([(q["r"], q["a"], q["c"]) for q in RES["PME"]], [(.38, .30, .45), (.26, .16, .36), (.26, .16, .35), (.13, .03, .24), (-.01, -.12, .10)], 6e-3); egal([(q["r"], q["a"], q["c"]) for q in RES["eau"]], [(-.12, -.26, .02), (-.12, -.27, .02), (-.02, -.16, .12), (.02, -.13, .17), (-.01, -.17, .14)], 6e-3)
egal([(q["r"], q["a"], q["c"], q["tau"]) for q in DYN], [(.01, -.09, .12, .90), (.05, -.07, .16, .72)], 6e-3)
for n, t in {"rien": ((0, 5), (0, 4), (0, 4), (0, 4), (0, 5)), "pluie seule": ((.25, 100), (0, 4), (-.01, 5), (-.01, 5), (-.01, 4)), "écho seul": ((.30, 100), (.30, 100), (.25, 100), (.21, 96), (.18, 89)), "pluie et écho": ((.36, 100), (.30, 100), (.27, 100), (.22, 99), (.19, 92))}.items(): egal(MON[n][:, 0], [a for a, _ in t], 6e-3); egal(100 * MON[n][:, 1], [b for _, b in t], .51)
z = tare(ETU["PME"]); U = np.linalg.svd(z)[0][:, :3]; egal(liens(z - U @ (U.T @ z))[1], .36)
# Corrigés
q, z = faux([3, 1, 1, 3], np.array([0, 1, 2.])); egal(q, -.5); egal(z[0], [-1, 1, 1, -1]); egal(z[0] @ W4.T, [1, 0, 0, 1]); egal([math.sqrt(40 / 90) * 45 * .2, -math.sqrt(200 / 18)], [6, -3.33]); egal((.38 - .26) / .38, .32)
print("Tous les nombres du chapitre 7 d'ECO7 et de ses corrigés sont confirmés.")
