"""Recalcule les nombres du chapitre 7 d'ECO5 et de ses corrigés.   python volumes/ECO5/code/07-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("07.py")))
MAIN, criteres, poids, KP, ETU, OPT, TOU, FAU, ECA, SANS, W, X, Y, nom, P1, P2, NOM = (g[q] for q in "MAIN criteres poids KP ETU OPT TOU FAU ECA SANS W X Y nom P1 P2 NOM".split()); N = 48; h = np.random.default_rng(75)
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# À la main
egal(MAIN["AIC"], [288.0, 278.0, 287.2, 288.4, 278.8], .051); egal(MAIN["BIC"], [298.4, 293.6, 300.2, 301.4, 297.0], .051); egal(poids(MAIN["AIC"]), [0, .59, .01, 0, .40]); egal(poids(MAIN["BIC"]), [.07, .75, .03, .02, .14])
# Propositions : optimisme (modèle juste, puis faux), seuils, changement de variable
q = 3; H = X @ np.linalg.pinv(X); e, f = h.normal(size=(2, N, 200000)); b = (np.eye(N) - H) @ (X[:, 1] ** 2 / 20)
for m in (0 * b, b): u, v = m[:, None] + e - H @ e, m[:, None] + f - H @ e; egal([(u * u).sum(0).mean(), (v * v).sum(0).mean()], [m @ m + N - q, m @ m + N + q], .12)
egal([100 * P1(2), 100 * P2(4), 100 * P1(math.log(48)), 100 * P2(2 * math.log(48)), 100 * P1(3.8415)], [15.7, 13.5, 4.9, 2.1, 5], .06); egal([math.log(48), math.log(1000)], [3.87, 6.9], .01)
z = h.normal(1, .5, 40); y = np.exp(z); l = lambda r: -.5 * len(r) * (math.log(2 * math.pi * r.var()) + 1); d = -(np.log(y) - z.mean()) ** 2 / (2 * z.var()) - .5 * math.log(2 * math.pi * z.var()) - np.log(y); egal(d.sum(), l(z) - np.log(y).sum(), 1e-9)
# Tableaux
V = {("PME", "AIC"): [35.7, 21.2, 36.1, 37.6, 21.4], ("PME", "BIC"): [43.2, 32.4, 45.4, 47.0, 34.5], ("industrie", "AIC"): [82.9, 73.1, 74.0, 78.0, 71.2], ("industrie", "BIC"): [90.4, 84.3, 83.4, 87.4, 84.3], ("eau", "AIC"): [69.3, 69.6, 66.3, 66.4, 67.6], ("eau", "BIC"): [76.7, 80.8, 75.6, 75.7, 80.7]}
for (q, c), w in V.items(): egal(ETU[q]["c"][c], w, .051)
assert [NOM[int(ETU[q]["c"][c].argmin())] for q in Y for c in ("AIC", "BIC")] == ["SLX", "SLX", "SDM", "SAR", "SAR", "SAR"]
egal([v for q in Y for v in ETU[q]["moy", "AICc"]], [-.84, .13, -1.43, .36, .02, .22]); egal([ECA[q][0] for q in Y], [1.6, 4.0, .1], .051); egal([ECA[q][1] for q in Y], [8, 2, 38], .51)
n = {(q, c): int((SANS[q, c][0] != SANS[q, c][1]).sum()) for q in Y for c in ("AIC", "BIC")}; assert [n[q, c] for c in ("AIC", "BIC") for q in Y] == [11, 2, 14, 0, 10, 12]; assert set(SANS["PME", "AIC"][0]) == {1, 4}
s = SANS["industrie", "BIC"][0]; assert (s == 1).sum() == 9 and nom[int(np.flatnonzero(s == 4)[0])] == "Jijel" and all(s[nom.index(k)] == 1 for k in ("Adrar", "Alger", "Tamanrasset")); s = SANS["eau", "AIC"][0]; assert (s == 3).sum() == 10 and all(s[nom.index(k)] == 3 for k in ("Illizi", "Ouargla", "Ghardaia")) and {nom[i] for i in np.flatnonzero(s == 1)} == {"Adrar", "Tamanrasset"} and {nom[i] for i in np.flatnonzero(s == 4)} == {"Constantine", "Relizane"}
egal(OPT[48], [8.8, 13.9, 11.8, 13.0, 18.4], .051); a = 2 * KP + 2 * KP * (KP + 1) / (48 - KP - 1); egal(a, [8.9, 14.0, 11.4, 11.4, 16.8], .051); egal([OPT[240][4], 14 + 112 / 232], [15.1, 14.5], .051)
VE = ("régression", "SLX", "SAR", "SEM", "SDM"); t = lambda n, c, k, w: egal([TOU[n, v][c][k] for v in VE], w, .51)
t(48, "AIC", "ok", [61, 69, 59, 47, 19]); t(48, "AICc", "ok", [72, 69, 62, 47, 10]); t(48, "BIC", "ok", [86, 56, 62, 41, 3]); t(240, "AIC", "ok", [68, 84, 85, 82, 93]); t(240, "BIC", "ok", [96, 98, 98, 92, 56]); t(48, "AICc", "couv", [90, 82, 73, 85, 81]); t(48, "AICc", "couvm", [95, 87, 79, 95, 82])
assert all(-.6 < TOU[48, v]["AICc"]["errm"] - TOU[48, v]["AICc"]["err"] < 3.6 for v in VE) and abs(FAU[48]["AIC"][0] - FAU[48]["BIC"][0]) < .5
# Corrigés 1, 3, 4, 5
c = criteres([-80, -76.5], [4, 6], 60); egal([c[k] for k in ("AIC", "AICc", "BIC")], [[168, 165], [168.7, 166.6], [176.4, 177.6]], .051); p = poids(np.array([0., 1, 4])); T = np.array([-1.2, -.6, -.9]); S = np.array([.3, .2, .2]); m = p @ T; r = np.sqrt(S ** 2 + (T - m) ** 2); egal(p, [.57, .35, .08]); egal([m, p @ r], [-.97, .38]); egal(r, [.38, .42, .21]); egal(2 * (-210 - (-45 - 170)), 10, 1e-9); egal(P1(3), .083, 6e-4)
egal(ETU["industrie"]["se"][1], .24)
print("Tous les nombres du chapitre 7 d'ECO5 et de ses corrigés sont confirmés.")
