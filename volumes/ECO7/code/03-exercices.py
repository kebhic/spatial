"""Recalcule les nombres du chapitre 3 d'ECO7 et de ses corrigés.   python volumes/ECO7/code/03-exercices.py      Une minute."""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("03.py")))
demi, pente, H, B3, X, Y, W, N, R1, DT, M, HA, MOD, ECH, PART, VIS, RES, SIM, fixe, mel, ENT, moran, nom, X3, Y3, XB = (g[q] for q in "demi pente H B3 X Y W N R1 DT M HA MOD ECH PART VIS RES SIM fixe mel ENT moran nom X3 Y3 XB".split())
def egal(a, b, tol=5.1e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# À la main
egal([H(0), B3, H(1), H(.5), H(.25)], [2, 1, 1.27, 1.6, 1.86]); egal((X3 - X3.mean(0) / 2).T, [[0, 2], [1, 3], [2, 4]]); egal((Y3 - Y3.mean(0) / 2).T, [[2, 6], [3, 7], [4, 8]]); Sw = ((X3 - X3.mean(0)) ** 2).sum(); Sb = 2 * ((X3.mean(0) - 4) ** 2).sum(); egal([Sw, Sb, (12 + 4) / 10, 28 / 22, 13 / 7], [6, 16, 1.6, 1.27, 1.86])
# Propositions
T, sm, se = 5, 3., 1.; J = np.ones((T, T)) / T; O = se * np.eye(T) + sm * np.ones((T, T)); f = math.sqrt(se / (T * sm + se)); A = np.eye(T) - (1 - f) * J; egal(A @ O @ A.T, se * np.eye(T), 1e-9); egal(np.linalg.det(O), se ** T / f ** 2, 1e-8); egal(np.linalg.inv(O), (np.eye(T) - J) / se + J / (T * sm + se), 1e-9); egal(sm * np.ones(T) @ np.linalg.inv(O), (1 - f * f) * np.ones(T) / T, 1e-9)
xw, xb = demi(X, 0), X.mean(0) - X.mean(); sw, sb = (xw ** 2).sum(), 11 * xb @ xb; bw = fixe(Y, X); egal(R1["b"][0], (sw * bw + R1["f"] ** 2 * sb * ENT) / (sw + R1["f"] ** 2 * sb), 1e-9); egal([M["b"][0], M["b"][1]], [bw, ENT - bw], 1e-8)
q = g["alea"](Y, [X, XB], F=np.array([.4])); egal(q["b"], M["b"], 1e-8); z = demi(Y, .3, False); egal((Y - .7 * Y.mean(0)) @ W.T, (Y @ W.T) - .7 * (Y @ W.T).mean(0), 1e-9)
# Tableaux
egal([mel(Y, X), R1["b"][0], bw], [.55, -.07, -.08]); egal([100 * (1 - R1["f"]), R1["f"]], [95, .05], .51); egal([R1["sm2"] ** .5, R1["s2"] ** .5], [.39, .07]); egal([DT[k][:3] for k in (2, 3, 5, 11)], [(.23, .08, -.09), (.13, 0, -.07), (.09, -.04, -.08), (.05, -.07, -.08)])
egal([M["b"][1], M["se"][1]], [.72, .11]); egal([M["b"][1] / M["se"][1], HA], [6.7, 13], .51); egal(M["b"][1] / M["se"][1], 6.7, .051)
a, b = ECH["aléatoires"], ECH["avec moyenne"]; egal(a["b"], [-.06, .01, -.36]); egal(a["se"], [.06, .05, .10]); egal(b["b"], [-.08, 0, -.23, .58]); egal(b["se"], [.06, .03, .07, .11]); egal([a["r"], b["r"]], [.19, .18], 6e-3)
egal([PART, 100 * moran(VIS), 100 * moran(RES)], [68, 25, 9], .51); o = np.argsort(RES); assert {"Tipaza", "Bordj Bou Arreridj", "Tindouf"} == {nom[i] for i in o[-3:]} and {"El Tarf", "Oum El Bouaghi", "Saida"} == {nom[i] for i in o[:3]}
egal([(SIM[r][0], SIM[r][2]) for r in (0, .2, .5)], [(.50, .50), (.50, .56), (.50, .66)], 6e-3); egal([(SIM[r][5], SIM[r][6]) for r in (0, .2, .5)], [(.083, .067), (.087, .087), (.085, .171)], 6e-4); egal([SIM[r][4] for r in (0, .2, .5)], [5, 20, 83], .51)
# Corrigés
egal([math.sqrt(1 / (3 * t + 1)) for t in (1, 5, 33)], [.5, .25, .1]); egal([1 - .23 ** 2, 1 - .052 ** 2], [.95, .997]); egal(-.082 + .716, ENT, 1.1e-3); egal(math.exp(.23) - 1, .26); assert np.corrcoef(XB, g["ana"])[0, 1] < -.2
print("Tous les nombres du chapitre 3 d'ECO7 et de ses corrigés sont confirmés.")
