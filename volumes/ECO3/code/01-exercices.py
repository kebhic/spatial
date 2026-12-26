"""Recalcule les nombres du chapitre 1 d'ECO3 et de ses corrigés.   python volumes/ECO3/code/01-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("01.py")))
E, LR, TA, R3, x3, y3, e3, W, WX, X, y, ind, nom, emploi, pop = (g[q] for q in "E LR TAILLE R3 x3 y3 e3 W WX X y ind nom emploi pop".split()); I = np.eye(48)
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(y3, [12, 19, 26]); egal(R3 @ y3, 19); egal(R3 @ x3, 2); egal(e3, [1.5, .5, -.5]); egal(.5 * R3 @ y3 + 5 + 4 * x3 - 2 * R3 @ x3 + e3, y3)
# Tableau des huit modèles : L, AIC, rho, lambda, beta, theta, total (analphabétisme)
T = {"linéaire": (-37.45, 82.9, 0, 0, -.89, 0, -.89), "SLX": (-30.53, 73.1, 0, 0, -.69, -.68, -1.38), "SAR": (-32.00, 74.0, .52, 0, -.63, 0, -1.32), "SEM": (-34.00, 78.0, 0, .53, -.60, 0, -.60), "SDM": (-28.58, 71.2, .34, 0, -.60, -.43, -1.57), "SDEM": (-28.88, 71.8, 0, .36, -.66, -.77, -1.44), "SAC": (-31.40, 74.8, .70, -.41, -.59, 0, -1.95), "GNS": (-28.44, 72.9, .54, -.32, -.58, -.20, -1.71)}
for m, t in T.items(): q = E[m]; egal([q["L"], q["rho"], q["lam"], q["b"][2], q["theta"][1], q["total"][1]], [t[0], *t[2:]]); egal(q["aic"], t[1], .051)
pc = {m: 100 * (1 - math.exp(q["total"][1] / 10)) for m, q in E.items()}; egal([pc[m] for m in ("SLX", "SAR", "linéaire", "SEM")], [12.9, 12.4, 8.5, 5.8], .051); reste = [pc[m] for m in pc if m not in ("linéaire", "SEM")]; egal([min(reste), max(reste)], [12.4, 17.7], .051)
egal([ind.min(), ind.max(), 1000 * emploi.sum() / pop.sum()], [2.1, 56.9, 15.3], .05); assert nom[ind.argmin()] == "Djelfa" and nom[ind.argmax()] == "Tipaza"; c = y - y.mean(); egal(c @ W @ c / (c @ c), .43)
# Le total est vérifié directement : on ajoute 1 partout à x
for m, q in E.items(): V = np.linalg.inv(I - q["rho"] * W); egal(V @ (q["b"][2] * np.ones(48) + q["theta"][1] * W @ np.ones(48)), q["total"][1], 1e-9)
# Descente
egal(LR["SDM", "SAR"][::2], [6.84, .033]); S = {("SDM", "SAR"): (9.8, 7.68), ("SDM", "SLX"): (8.6, 4.98), ("SDM", "SEM"): (8.5, 7.32), ("SDEM", "SLX"): (9.8, 5.29), ("GNS", "SAC"): (10.3, 7.64), ("GNS", "SDM"): (3.7, 3.34)}
for k, v in S.items(): egal(TA[k][:2], v, .051)
egal(TA["SDM", "SAR"][2], .07); assert {k for k, v in TA.items() if v[2] < .05} == {("SLX", "linéaire"), ("SAR", "linéaire"), ("SEM", "linéaire"), ("SDM", "SEM"), ("SDEM", "SEM"), ("SAC", "SEM")} and len(TA) == 13
# Proposition 4.4 : échanger rho et lambda ne change pas la loi
r, l, a = .6, .2, 4; A = lambda r, l: (I - l * W) @ (I - r * W); egal(A(r, l), A(l, r), 1e-12); a2 = a * (1 - l) / (1 - r); egal(a2, 8); egal([a / (1 - r), a2 / (1 - l)], [10, 10])
# Corrigés
assert [E[m]["k"] for m in ("SLX", "SAC", "SDEM", "SDM")] == [6, 6, 7, 7]; egal([(5 - 2) / .6, 6 / .6, 5 / .6], [5, 10, 8.33]); egal([2 * (-28.88 + 34), 2 * (-28.44 + 28.58)], [10.24, .28]); egal([LR["SDEM", "SEM"][0], LR["GNS", "SDM"][0]], [10.23, .29]); egal([math.exp(-.45), math.exp(-2.45)], [.64, .09]); egal(1 / math.exp(-2.45), 11, .7)
print("Tous les nombres du chapitre 1 d'ECO3 et de ses corrigés sont confirmés.")
