"""Recalcule les nombres du chapitre 5 d'ECO4 et de ses corrigés.   python volumes/ECO4/code/05-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("05.py")))
Z, W, X, Y, nom, ETU, FORCE, TAILLE, TH, QUI, PART, L4, U, XX = (g[q] for q in "Z W X Y nom ETU FORCE TAILLE TH QUI PART L4 U XX".split()); h = np.random.default_rng(12)
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# Le lac et l'exercice 1
x = g["x4"]
for e, y0, v0, iv, mc in (([0, 1, 3, -1], [4, 3, 4, 1], [2, 4, 2, 4], .5, 24 / 36), ([0, 3, 0, 0], [4.5, 4.5, 1.5, 1.5], [3, 3, 3, 3], 1, 22.5 / 27)):
    y = np.linalg.solve(np.eye(4) - .5 * L4, x + e); v, w = L4 @ y, L4 @ x; egal(y, y0, 1e-9); egal(v, v0, 1e-9); egal([w @ y / (w @ v), y[1:] @ v[1:] / (v[1:] @ v[1:])], [iv, mc], 1e-9); q = np.linalg.lstsq(np.column_stack([v, x]), y, rcond=None)[0]; egal(q[0], mc, 1e-9)
egal(L4 @ L4 @ L4, L4, 1e-12); egal(sorted(np.linalg.eigvals(L4).real), [-1, 0, 0, 1], 1e-9)
# Propositions : identité, moyenne nulle avec des variances inégales, meilleur instrument, limite avec un effet direct
A = U.W @ np.linalg.inv(U.I - .5 * U.W); xb = XX[:, 1]; m = U.M @ A @ xb; H = U.M @ (U.W @ xb); s = np.exp(xb / 2); E = s[:, None] * h.normal(size=(900, 20000)); t = H @ E; assert abs(t.mean()) < 4 * t.std() / math.sqrt(20000)
y = np.linalg.solve(U.I - .5 * U.W, xb + E[:, 0]); v = U.M @ (U.W @ y); egal(H @ y / (H @ v) - .5, H @ E[:, 0] / (H @ v), 1e-9)
for z in (H, U.M @ (U.W @ U.W @ xb), U.M @ h.normal(size=900), m): assert z @ z / (z @ m) ** 2 >= 1 / (m @ m) - 1e-12
for th in (.1, .25, .5): y = np.linalg.solve(U.I - .5 * U.W, (xb + th * U.W @ xb)[:, None] + h.normal(size=(900, 4000))); egal(.5 + th * (H @ H) / (H @ U.M @ A @ (xb + th * U.W @ xb)), np.median((H @ y) / (H @ (U.W @ y))), .01)  # un seul instrument, Wx
# Tableaux
for q, z in (("PME", [.25, .17, 1.18, .36, .48, .35, 2.76]), ("industrie", [.52, .14, 1.08, .24, .48, .46, 2.03]), ("eau", [.41, .17, .93, .31, .19, .23, 1.89])): e = ETU[q]; d = e["WX et W2X"]; egal([e["ml"], e["seml"], d["r"], d["se"], d["p"], *d["bords"]], z)
egal([ETU[q]["WX et W2X"]["F"] for q in ETU], [15.6, 15.1, 14.7], .06); egal([ETU[q]["iS"] for q in ETU], [6.7, 11.6, 1.1], .06); egal([ETU[q]["iS"] + ETU[q]["iC"] for q in ETU], [33, 54.8, 34.9], .06); egal([1 / ETU["PME"]["part"], 1 / ETU["eau"]["part"]], [5, 31.5], .06); egal([100 * ETU["PME"]["part"], 100 * ETU["eau"]["part"]], [20, 3], .51)
for q, z in (("PME", [.38, .98, 1, 21]), ("industrie", [.64, .79, 3, 12]), ("eau", [.77, .62, 35, 27])): e = QUI[q]; egal([np.median(e["sar"]["p"]), np.median(e["slx"]["p"])], z[:2]); egal([e["psar"], e["pslx"]], z[2:], .51)
o = np.argsort(-PART); assert [nom[i] for i in o[:4]] == ["Tamanrasset", "Tindouf", "Bechar", "Ghardaia"]; egal(PART[o[:4]], [9, 9, 6, 6], .51); egal(PART[o[:10]].sum(), 58, .51); assert (PART < 2).sum() > 24
for f, z in ((0, [3, .72, .94, .43, 45, .41]), (.5, [5.3, .70, .76, .37, 25, .42]), (1, [13, .63, .61, .25, 5, .44]), (2, [42.8, .56, .54, .14, 0, .46]), (4, [157.5, .52, .51, .07, 0, .49])): e = FORCE[f]; egal(e["F"], z[0], .06); egal([e["mco"], *e["dmc"], e["ml"][0]], [z[1], z[2], z[3], z[5]]); egal([e["hors"], e["ar"]], [z[4], 95], .51)
egal(FORCE[0]["F10"], 7, .51)
for n, z in ((100, [35, .14, .09]), (400, [31, .08, .05]), (900, [35, .05, .03])): e = TAILLE[n]; egal(100 * e["part"], z[0], .51); egal([e["dmc"][1], e["ml"][1]], z[1:]); egal(1 / e["part"], 3, .3)
for t, z in ((0, [.5, .5, 94, 6]), (.1, [.57, .52, 68, 9]), (.25, [.66, .56, 4, 35]), (.5, [.78, .62, 0, 93])): e = TH[t]; egal([e["dmc"][0], e["ml"][0]], z[:2]); egal([e["cov"], e["sar"]], z[2:], .51)
# Corrigés 3, 4, 5, 7
egal(1 / (1 - 1.18), -5.6, .06); s2 = np.exp(h.normal(size=48)); A = Z.A(.5) if hasattr(Z, "A") else W @ np.linalg.inv(np.eye(48) - .5 * W); E = np.sqrt(s2)[:, None] * h.normal(size=(48, 400000)); q = np.einsum("ij,ij->j", A @ E, E); assert abs(q.mean() - s2 @ np.diag(A)) < 4 * q.std() / math.sqrt(400000)
egal([1 / math.sqrt(6.7), 1 / math.sqrt(1.1), 33 / 6.7], [.39, .95, 4.9], .03); egal(34.9 / 1.1, 32, .51); egal(48 * 32, 1500, 50); egal([QUI["PME"]["beta"][1], QUI["PME"]["theta"][1]], [-.32, -.54]); egal(.54 / .32, 1.7, .06)
H, w = Z.M @ W @ X[:, 2], Z.M @ W @ W @ X[:, 2]; assert abs(H @ w) > .1 * (H @ H)
print("Tous les nombres du chapitre 5 d'ECO4 et de ses corrigés sont confirmés.")
