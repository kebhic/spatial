"""Recalcule les nombres du chapitre 6 d'ECO7 et de ses corrigés.   python volumes/ECO7/code/06-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("06.py")))
P8, x8, y8, ST, DY, TE, PE, CR, obs, th, JK, AH, ES, rs, SS, SO, PIS, G, ACT, GEO, nom, N, Y, modele = (g[q] for q in "P8 x8 y8 ST DY TE PE CR obs th JK AH ES rs SS SO PIS G ACT GEO nom N Y modele".split())
def egal(a, b, tol=5.1e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# À la main
d1, d2 = P8[1] - P8[0], P8[2] - P8[1]; egal([d1.sum(), d2.sum(), d1 @ d2, d1 @ d1], [0, 0, -8, 16]); egal((x8 * y8).sum() / (x8 ** 2).sum(), -.5); egal(d1, [0, 0, -2, -2, 2, 2, 0, 0]); egal(d2, [0, -2, 2, 0, 0, -2, 2, 0])
# Propositions
h = np.random.default_rng(4); t = .9; n = 400000; y = [h.normal(size=n) / math.sqrt(1 - t * t)]; [y.append(t * y[-1] + h.normal(size=n)) for _ in range(2)]; a, b = y[1] - y[0], y[2] - y[1]; v = 1 / (1 - t * t); egal(a @ b / (a @ a), (t - 1) / 2, .01); egal(y[0] @ a / n, -(1 - t) * v, .02); egal(-.05, (t - 1) / 2, 1e-9)
f = lambda t: (1 + t * t) / (1 - t * t); egal(f(.9), 9.5, .051); egal(19 / f(.9), 2, .051); egal([(1 + .9) / 19, -(1 + .9) / 40], [.1, -.0475])
# Tableaux
Ts = (2, 5, 11, 19, 40); egal([CR[k][0] for k in Ts], [-.04, .43, .67, .77, .84]); egal([100 * CR[k][3] for k in Ts], [5, 12, 27, 36, 44], .51); egal([100 * CR[k][2] for k in Ts], [6, 6, 6, 4, 5], .51)
egal([(q["r"], q["a"], q["c"]) for q in (ST, DY, TE)], [(.34, .26, .42), (.01, -.09, .12), (.03, -.08, .14)]); egal([q["LR"] for q in (ST, DY, TE)], [59.7, .1, .2], .051); egal([DY["b"], TE["b"]], [(.90, -.01), (.75, .11)]); egal([DY["se"], TE["se"]], [(.02, .02), (.04, .07)]); egal([q["s"] for q in (ST, DY, TE)], [.092, .029, .028], 6e-4); egal([q["b"][0] for q in PE.values()], [.91, .79])
egal([rs.mean(), np.mean([q["LR"] > 3.8415 for q in SS]), (rs >= ST["r"]).mean()], [.41, 1, .84], 6e-3); egal([GEO["sans"], GEO["avec"]], [(.15, 1.4), (0, 6.6)], .051); egal([GEO["sans"][0], GEO["avec"][0]], [.15, 0]); egal(g["auto"](ST["e"]), .83)
egal([obs[0], th[0], JK[0]], [.904, .947, .978], 6e-4); egal(AH[0], -10.7, .051); egal(AH[1], .002, 6e-4); egal(ES[:, :2].mean(0), [.90, 1.00], 6e-3); egal([math.log(.5) / math.log(q) for q in (.904, .947, .978)], [6.9, 12.7, 31.2], .051)
egal([(q["b"][3], q["se"][3]) for q in PIS.values()], [(.003, .006), (.013, .011), (.018, .010)], 6e-4); egal([q["b"][3] / q["se"][3] for q in PIS.values()], [.5, 1.2, 1.9], .051); i = nom.index; k = G["corrigé"][1]; egal([k[i("Bouira")], k[i("Tipaza")], k[i("Saida")], G["direct"][1][i("Saida")]], [.29, .29, -.46, -.18]); egal(np.corrcoef(k, G["direct"][1])[0, 1], .87)
# Corrigés
M = np.array([[1, 3, 2], [4, 3, 5], [2, 2, 0], [5, 4, 5.]]); a, b = M[:, 1] - M[:, 0], M[:, 2] - M[:, 1]; egal([a.sum(), b.sum(), a @ b, a @ a, a @ b / (a @ a), 1 + 2 * (a @ b) / (a @ a)], [0, 0, -5, 6, -.83, -.67]); egal([f(.5), 20 / f(.5), 20 / f(.9), f(.95), 20 / f(.95)], [1.67, 12, 2.1, 19.5, 1.03], .051); egal([.02 / .1, .02 / .05], [.2, .4])
print("Tous les nombres du chapitre 6 d'ECO7 et de ses corrigés sont confirmés.")
