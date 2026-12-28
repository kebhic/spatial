"""Recalcule les nombres du chapitre 6 d'ECO6 et de ses corrigés.   python volumes/ECO6/code/06-exercices.py"""
import contextlib, io, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("06.py")))
LOC, GLO, SS, TAB, RHO, PROX, DUEL, CHOIX, W, C, O, E, nom, cercles, portee, table, trois = (g[q] for q in "LOC GLO SS TAB RHO PROX DUEL CHOIX W C O E nom cercles portee table trois".split()); I = np.eye(48); inv = np.linalg.inv; k = nom.index
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(LOC[:, 0], [6, 3, 0], 1e-9); egal(GLO[:, 0], [7, 2, 1], 1e-9); egal([LOC.sum(1), GLO.sum(1)], 12, 1e-9)
# Propositions
b, r = 1.7, .6; egal((b * I + b * r / (1 - r) * W).sum(1), b / (1 - r), 1e-9); S = inv(I - r * W) @ (b * I - .4 * W); assert (np.abs(S) > 1e-12).all() and (np.abs((b * I - .4 * W)[O >= 2]) == 0).all(); q = np.arange(400); egal(((1 - r) * r ** q * q).sum(), r / (1 - r), 1e-9)
r = E["SAR"]["r"]; egal(r / (1 - r), 1.1, .051); egal(E["SDM"]["r"], .34)
# Tableaux
j = k("Djelfa"); egal([10 * -trois(SS[m])[2] for m in ("SLX", "SAR")], [13.8, 13.2], .051)
for n, p, a, c in (("Djelfa", 0, 6.9, 6.7), ("Laghouat", 1, 1.7, 1.1), ("M’sila", 1, 1.0, .7), ("Tamanrasset", 2, 0, .3), ("El Bayadh", 2, 0, .2)): i = k(n); assert O[i, j] == p; egal([-10 * SS["SLX"][i, j], -10 * SS["SAR"][i, j]], [a, c], .0521)
for m, v, d in (("SLX", (50, 50, 0, 0), 174), ("SAR", (51, 35, 11, 3), 217), ("SDM", (41, 49, 9, 1), 198)): egal(cercles(SS[m]), v, .51); egal(portee(SS[m]), d, .51)
for m, v in {"SLX": (4.9, 3, 4, 8), "SAR": (8.2, 5, 11, 17), "SDM": (6.7, 4, 8, 13)}.items(): T = TAB[m]; egal([T.mean(), T[k("Alger")], T[k("Laghouat")], T[j]], v, .051)
assert TAB["SAR"].argmax() == j and {nom[i] for i in np.flatnonzero(TAB["SAR"] == 3)} == {"Illizi", "Tindouf"}; egal([RHO[.8][0], RHO[.9][0]], [19, 28], .51)
egal([DUEL["PME"], DUEL["industrie"], DUEL["eau"]], [(-7.4, -.2), (-.5, .3), (1.7, .3)], .051)
for (m, i), v in {("SAR", 0): (83, 96, 100, 100, 100), ("SAR", 1): (98, 100, 100, 100, 100), ("SDM", 0): (60, 64, 71, 79, 87), ("SDM", 1): (53, 59, 69, 76, 85)}.items(): egal([CHOIX[m, c][i] for c in (1, 2, 5, 10, 20)], v, .51)
for (n, m), v in {("Contiguïté", "SLX"): (8, 5), ("Contiguïté", "SAR"): (47, 8), ("Distance inverse, carré", "SLX"): (47, 16), ("Distance inverse, carré", "SAR"): (47, 13)}.items(): assert PROX[n, m][2] == v[0]; egal(PROX[n, m][3], v[1], .51)
assert table(SS["SAR"], .8).mean() < TAB["SAR"].mean()
# La vraisemblance rapide, contre un calcul direct pour le SDEM
y = g["Y"]["industrie"]; X = g["XL"]; best = -1e9
for l in g["GR"]: A = I - l * W; F = A @ X; u = A @ y; u = u - F @ np.linalg.lstsq(F, u, rcond=None)[0]; best = max(best, np.linalg.slogdet(A)[1] - 24 * np.log((u ** 2).sum()))
egal(g["vrais"](y[:, None, None], "SDEM")[0], best, 1e-8)
# Corrigés
egal(LOC[:, 1], [6, 6, 6], 1e-9); egal(GLO[:, 1], [4, 8, 4], 1e-9); egal([2 / .4, 2 * .6 / .4, .6 / .4, 3 / 5, .36], [5, 3, 1.5, .6, .36], 1e-9); v = np.array([5, 2, 1, 1, .5, .3, .2])[:, None]; assert table(v)[0] == 4 and table(v, .8)[0] == 3
r = .37; egal(1 - (1 + r) * (1 - r), r * r, 1e-12); egal(.05 ** .5, .22); assert {nom[i] for i in np.argsort(SS["SAR"][:, j])[:9]} == {nom[i] for i in np.flatnonzero(C[j])} | {"Djelfa"}
print("Tous les nombres du chapitre 6 d'ECO6 et de ses corrigés sont confirmés.")
