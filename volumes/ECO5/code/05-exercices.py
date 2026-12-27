"""Recalcule les nombres du chapitre 5 d'ECO5 et de ses corrigés.   python volumes/ECO5/code/05-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("05.py")))
MAIN, COU, GAM, ETU, TOU, CAR, W, X, XL, C, nom, NOM, P1, P2, PHI, w, STR = (g[q] for q in "MAIN COU GAM ETU TOU CAR W X XL C nom NOM P1 P2 PHI w STR".split()); N = 48; h = np.random.default_rng(55)
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal([MAIN[k] for k in (("régression", "SAR"), ("régression", "SEM"), ("SAR", "SDM"), ("SEM", "SDM"), ("SLX", "SDM"), ("régression", "SLX"))], [2.8, 1.6, 12.4, 13.6, 1.2, 14.0], 1e-9)
# Propositions : oubli, fausses alertes, couverture après choix (simulation indépendante du calcul)
b, th = np.array([1, -.2, -.6]), np.array([0, .3, -.4]); m = X @ b + W @ X @ th; egal(np.linalg.lstsq(X, m, rcond=None)[0], b + np.linalg.solve(X.T @ X, X.T @ (W @ X)) @ th, 1e-9); V = np.linalg.inv(XL.T @ XL)[:3, :3] - np.linalg.inv(X.T @ X); assert np.linalg.eigvalsh((V + V.T) / 2).min() > -1e-10; egal([1 - .95 ** 3, 1 - .95 ** 10, 1 - .95 ** 30], [.14, .40, .79])
for r in (.5, .7, .9):
    k = COU[r].argmin(); ga = GAM[k]; s = 1 / math.sqrt(1 - r * r); K = 400000; x = np.array([1., 0]); z = np.array([r, math.sqrt(1 - r * r)]); y = ga * z[:, None] + h.normal(size=(2, K)); gh = (z @ y - r * (x @ y)) * s * s; gr = x @ y - r * gh; pe = x @ y; q = np.abs(gh) > 1.959964 * s; egal(np.mean(np.where(q, np.abs(gr) < 1.959964 * s, np.abs(pe) < 1.959964)), COU[r][k], 4e-3); assert abs(np.corrcoef(pe, gh)[0, 1]) < .01 and 2 <= ga <= 4
egal([100 * COU[r].min() for r in (.5, .7, .9)], [87, 73, 38], .51)
# Études
v = {q: [ETU[q, "v"][k] for k in STR] for q in ("PME", "industrie", "eau")}; assert v == {"PME": ["régression", "SLX", "SLX"], "industrie": ["SAR", "SDM", "SDM"], "eau": ["SAR", "SAR", "SAR"]}
egal([float(z["t"][0]) for q in ("PME", "industrie", "eau") for z in ETU[q]], [-.48, -.86, -.54, -.52, -.81, -.89, -1.38, -1.32, -.60, -1.57, .04, -.18, .07, .09, -.34]); lr = {q: ETU[q, "lr"] for q in v}; egal([P1(lr["PME"][0]), P1(lr["industrie"][0]), P2(lr["industrie"][1]), P2(lr["eau"][1]), P2(lr["eau"][2])], [.19, .048, .033, .27, .26])
i = nom.index("Djelfa"); c = CAR["PME", "régression"]; d = CAR["PME", "SLX"]; assert C[i].sum() == 8; egal([c[i], d[i], d[C[i] > 0].mean(), d[nom.index("Laghouat")], np.delete(c, i).max()], [27, 17, 4.7, 7.0, 0], .4); egal([d[C[i] > 0].mean(), d[nom.index("Laghouat")]], [4.7, 7.0], .06)
# Tournoi
VE = ("régression", "SLX", "SAR", "SEM", "SDM"); S3 = tuple(STR)
def tab(n, k, S, w): egal([[TOU[n, t][s][k] for s in S] for t in VE], w, .51)
tab(48, 0, S3, [[92, 82, 87], [0, 69, 69], [69, 57, 31], [41, 40, 36], [0, 5, 32]]); tab(240, 0, S3, [[92, 87, 88], [0, 94, 94], [96, 94, 2], [96, 89, 85], [0, 87, 99]]); tab(48, 4, S3 + ("toujours SDM", "vérité connue"), [[93, 90, 91, 90, 95], [34, 76, 73, 89, 95], [68, 70, 68, 88, 87], [89, 86, 86, 90, 92], [80, 82, 81, 87, 87]]); tab(48, 3, S3 + ("toujours SDM",), [[12, 13, 13, 19], [31, 12, 13, 10], [23, 21, 23, 19], [18, 19, 20, 36], [19, 14, 14, 13]])
egal([TOU[240, "SAR"]["voisines d'abord"][5][4], TOU[48, "SAR"]["descente"][5][1]], [96, 15], .51)
# Corrigés 1, 4, 5
L = dict(reg=-95, slx=-93.5, sar=-91, sem=-92.8, sdm=-89.6); e = lambda a, b: 2 * (L[a] - L[b]); egal([e("sar", "reg"), e("sem", "reg"), e("sdm", "sar"), e("sdm", "sem"), e("sdm", "slx")], [8, 4.4, 2.8, 6.4, 7.8], 1e-9)
x = np.array([0., 1, 2]); W3 = np.array([[0, 1, 0], [.5, 0, .5], [0, 1, 0]]); y = x + W3 @ x; egal(y, [1, 2, 3], 1e-9); egal([x @ y / (x @ x), 1 + x @ W3 @ x / (x @ x)], 1.6, 1e-9); s = 1 / math.sqrt(1 - .64); egal([s, 2 / s, 1 - PHI(1.96 - 2 / s) + PHI(-1.96 - 2 / s), 1 - PHI(1.96 - 1.6)], [1.67, 1.2, .22, .36])
print("Tous les nombres du chapitre 5 d'ECO5 et de ses corrigés sont confirmés.")
