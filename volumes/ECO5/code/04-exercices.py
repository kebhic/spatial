"""Recalcule les nombres du chapitre 4 d'ECO5 et de ses corrigés.   python volumes/ECO5/code/04-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("04.py")))
MAIN, ETU, FAC, TAI, FCT, PFC, CON, m, d, W, X, XL, Y, nom, P1, P2 = (g[q] for q in "MAIN ETU FAC TAI FCT PFC CON m d W X XL Y nom P1 P2".split()); N = 48
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# À la main
egal([MAIN[k] for k in ("s0", "s1", "R2", "LM", "LR", "W", "t2", "p")], [18, 1.8, .9, 3.6, 9.21, 36, 18, .051])
def formes(b, r, t, vb=.04, vr=.01, vt=.09): a = t + r * b, vt + b * b * vr + r * r * vb; c = t / b + r, vt / b ** 2 + (t / b ** 2) ** 2 * vb + vr; return a[0], a[1], a[0] ** 2 / a[1], c[0], c[1], c[0] ** 2 / c[1]
egal(formes(2, .5, -.6), [.4, .14, 1.14, .2, .033, 1.20]); egal(formes(.3, .5, -.6), [-.45, .101, 2.01, -1.5, 2.79, .81])
# Vraisemblances recalculées sans grille, information vérifiée par différences finies
def L(y, X, r, l): A, B = np.eye(N) - r * W, np.eye(N) - l * W; Z = B @ X; u = B @ A @ y; e = u - Z @ np.linalg.lstsq(Z, u, rcond=None)[0]; return np.linalg.slogdet(A)[1] + np.linalg.slogdet(B)[1] - N / 2 * math.log(e @ e / N)
for q, y in Y.items():
    (r, _, lr, wr), (l, _, ll, wl) = ETU[q]["SAR"][:4], ETU[q]["SEM"][:4]; L0 = L(y, X, 0, 0); egal([2 * (L(y, X, r, 0) - L0), 2 * (L(y, X, 0, l) - L0)], [lr, ll], 1e-3); k = 1e-3; assert L(y, X, r, 0) >= max(L(y, X, r + k, 0), L(y, X, r - k, 0)) and L(y, X, 0, l) >= max(L(y, X, 0, l + k), L(y, X, 0, l - k))
    f = FAC[q]; egal(2 * (L(y, XL, f["rho"], 0) - L(y, X, 0, l)), f["lr"], 1e-3); egal(f["att"], -f["rho"] * f["b"], 1e-9)
Z = np.column_stack([X, W @ X[:, 1:]]); y = Y["industrie"]; l = .4; b = np.array([1, -.1, -.6]); u = (np.eye(N) - l * W) @ (X @ b); egal(u, Z @ [.6 * b[0], b[1], b[2], -l * b[1], -l * b[2]], 1e-9)      # le SEM est un SDM contraint
# Tableaux
V = {("PME", "SAR"): [1.51, 1.67, 2.06, .22, .22, .20], ("PME", "SEM"): [.03, .11, .41, .87, .77, .60], ("industrie", "SAR"): [10.91, 10.89, 15.06, 0, 0, 0], ("industrie", "SEM"): [5.65, 6.90, 12.27, .007, .015, .008], ("eau", "SAR"): [5.88, 5.00, 5.87, .012, .039, .040], ("eau", "SEM"): [5.09, 4.91, 6.71, .018, .052, .049]}
for (q, k), w in V.items(): egal(ETU[q][k][1:4], w[:3]); egal(ETU[q][k][4:], w[3:], 6e-3 if q == "PME" else 1.5e-3)
egal([P1(12.27), P1(5.65)], [.0005, .017], 6e-4); assert ETU["eau"]["SAR"][1] > ETU["eau"]["SAR"][2]
F = {"PME": [20.19, 0, 0, 24.70, 4.39, 1.89], "industrie": [10.83, .004, .013, 11.36, 4.16, 2.16], "eau": [2.73, .26, .33, 2.78, 1.27, 1.55]}
for q, w in F.items(): f = FAC[q]; egal([f["lr"]] + f["w"], [w[0]] + w[3:]); egal([P2(f["lr"]), f["p"]], w[1:3], 6e-3 if q == "eau" else 1e-3)
egal([FAC["PME"]["sar"], FAC["PME"]["slx"], P1(FAC["PME"]["slx"]), FAC["PME"]["b"][0]], [18.63, 1.75, .19, -.03]); assert all((FAC[q]["th"] < FAC[q]["att"]).all() for q in ("PME", "industrie"))
egal(TAI["rien"], [4.0, 5.9, 7.8, 3.5, 7.1, 11.3, 70, 86], .5); egal([FCT[k][i] for k in ("SEM, 0,5", "SEM, 0,8", "SAR, 0,3", "SAR, 0,5", "SLX") for i in (0, 4)], [9, 4, 11, 6, 17, 49, 37, 94, 77, 100], .51); egal([PFC[q] for q in Y], [11, 28, 10], .51); egal([FCT["SLX"][5], FCT["SLX"][7]], [100, 1], .51)
c = CON["PME"]; w = nom.index; egal([c.sum(), c[w("Tindouf")]], [20.19, 6.9], .06); assert c.sum() - c.max() > 5.99; o = lambda c, k: {nom[i] for i in np.argsort(-c)[:k]}; assert o(c, 5) == {"Tindouf", "Adrar", "Bejaia", "El Oued", "Tizi Ouzou"} and o(CON["industrie"], 4) == {"Bejaia", "Bechar", "Boumerdes", "Tindouf"} and {nom[i] for i in np.argsort(c)[:2]} == {"Illizi", "Tipaza"} and {nom[i] for i in np.argsort(CON["industrie"])[:2]} == {"Tiaret", "Sidi Bel Abbes"}
# Corrigés 1, 3, 4, 5, 7
t = lambda n, R: [n * R, -n * math.log(1 - R), n * R / (1 - R)]; egal([2 * 2.5, (.36 / .15) ** 2], [5, 5.76], 1e-9); egal(t(20, .15), [3, 3.25, 3.53]); egal(t(200, .015), [3, 3.02, 3.05]); egal([2 * 1.5, 2 * 5.5, 2 * 4], [3, 11, 8], 1e-9); egal([math.erfc(math.sqrt(7.8147 / 2)) + math.sqrt(2 * 7.8147 / math.pi) * math.exp(-7.8147 / 2)], .05, 1e-4)
egal([-.4 * 1.2, 1.5 / .6, .72 / .6], [-.48, 2.5, 1.2], 1e-9); r, c = .7, 30.; egal(r ** 6 / ((3 * r * r) ** 2 / c), c * r * r / 9, 1e-9)
print("Tous les nombres du chapitre 4 d'ECO5 et de ses corrigés sont confirmés.")
