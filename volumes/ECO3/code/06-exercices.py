"""Recalcule les nombres du chapitre 6 d'ECO3 et de ses corrigés.   python volumes/ECO3/code/06-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("06.py")))
LAC, ETUDE, PROFIL, MONDES, COUV, W, A, P, P2, dix, autres, nom, X, ana = (g[q] for q in "LAC ETUDE PROFIL MONDES COUV W A P P2 dix autres nom X ana".split())
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(LAC[2][0], [7.67, 3.33, 1.67, 3.33]); egal([LAC[t][1:] for t in (2, 0, -3)], [[7.67, 8.33, 16], [7, 5, 12], [6, 0, 6]])
# Propositions : développement en puissances, variable oubliée
I = np.eye(48); r, b, t = .4, 1.3, -.2; S = np.linalg.solve(I - r * W, b * I + t * W); Z, M = b * I, I
for m in range(1, 80): M = M @ W; Z = Z + r ** (m - 1) * (t + r * b) * M
egal(S, Z, 1e-12); egal(S.sum() / 48, (b + t) / (1 - r), 1e-12); egal([float(q) for q in A.effets(r, b, t)][:2], [np.trace(S) / 48, S.sum() / 48 - np.trace(S) / 48], 1e-9)
h = np.random.default_rng(1); x, v = h.normal(size=(2, 48)); z = np.linalg.solve(I - r * W, .7 * x + v); y = b * x + z; egal(y, r * W @ y + (b + .7) * x - r * b * W @ x + v, 1e-12)
# Application
p, q = ETUDE["pme"], ETUDE["ind"]; egal([p["r"], q["r"], *p["b"][1:], *q["b"][1:]], [-.30, .34, -.03, -.36, -.27, -.68, -.04, -.60, -.27, -.43]); egal([p["S"][5], q["S"][5], *p["S"][1:5], *q["S"][1:5]], [.22, .17, .03, .10, .06, .18, .05, .16, .10, .29])
egal([e[k][0] for e in (p, q) for k in ("urbanisation", "analphabétisme")], [[-.01, -.22, -.23], [-.33, -.48, -.81], [-.06, -.41, -.47], [-.65, -.92, -1.57]]); egal([e[k][1][2] for e in (p, q) for k in ("urbanisation", "analphabétisme")], [[-.34, -.14], [-1.04, -.61], [-.92, -.15], [-2.53, -.92]]); egal(q["analphabétisme"][1][1], [-1.85, -.28])
egal([p["LR"], q["LR"]], [[1.75, 18.63, 20.19], [3.90, 6.84, 10.83]]); egal([p["p"][0], *q["p"]], [.23, .08, .06, .01]); assert p["p"][1] < .0015 and p["p"][2] < .001; egal([p["aic"][0], p["aic"][3]], [21.2, 21.4], .051)
def profil(n): o, ok = PROFIL[n]; e = o[ok]; return [e[0, 0], e[-1, 0], e[0, 2], e[-1, 2], e[:, 5].min(), e[:, 5].max()]
egal(profil("pme"), [-.70, .10, -.87, -.49, -.89, -.76]); egal(profil("ind")[4:], [-1.93, -1.40])
# Mondes simulés : colonnes zéro, SLX, SAR, SDM, meilleur AIC
K = ["rien ne déborde", "SLX", "SAR", "SEM", "SDM"]; m = MONDES[48]; egal([m[k][0] for k in K], [0, -.6, -.56, 0, -1.12]); egal([m[k][1][1:4] for k in K], [[-.01, .03, 0], [-.59, -.23, -.57], [-.40, -.48, -.52], [0, -.29, 0], [-.78, -.85, -1.01]])
egal([m[k][2][1:] for k in K], [[.25, .12, .25, .17], [.25, .40, .26, .28], [.33, .29, .39, .39], [.30, .36, .39, .31], [.45, .47, .44, .46]]); egal([MONDES[625][k][2][1:] for k in K], [[.06, .03, .06, .04], [.06, .27, .07, .06], [.15, .07, .10, .08], [.08, .32, .10, .06], [.25, .10, .11, .11]])
egal([MONDES[n]["oubli"][j] if j == 3 else MONDES[n]["oubli"][1][3] for n in (48, 625) for j in (3, 1)], [-.62, -.25, -.62, -.28]); egal([COUV[n][2] for n in ("pme", "ind")], [91, 90], .6)
egal([P[dix].mean(), P[autres].mean(), P2[dix].mean(), P2[autres].mean()], [30, 4.3, 30, 5.0], .5); egal([P[nom.index(w)] for w in ("Chlef", "Laghouat", "Mascara")], [23, 21, 18], .5); assert set(dix) == set(np.argsort(-ana)[:10])
# Corrigés 1, 3, 7
egal([3 / .6, (2 - .8) / .6], [5, 2], 1e-9); egal([p["r"], p["b"][2], p["b"][4]], [-.296, -.363, -.682], 6e-4); egal((-.363 - .682) / 1.296, -.806, 6e-4); egal(100 * (math.exp(-.806) - 1), -55, .5); egal(-.3 - .3 / .5, -.9, 1e-9); egal(MONDES[625]["oubli"][3] + MONDES[625]["oubli"][1][3], -.90, .011)
print("Tous les nombres du chapitre 6 d'ECO3 et de ses corrigés sont confirmés.")
