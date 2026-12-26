"""Recalcule les nombres du chapitre 7 d'ECO3 et de ses corrigés.   python volumes/ECO3/code/07-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("07.py")))
LAC, ETUDE, CHOIX, MONDE, DEC, TOT, W, WX, nom = (g[q] for q in "LAC ETUDE CHOIX MONDE DEC TOT W WX nom".split())
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(LAC["sdem"], [6, 1, 0, 1]); egal(LAC["sdm"], [7.67, 3.33, 1.67, 3.33]); egal(LAC["choc"], [7, 2, 1, 2]); egal([LAC["sdem"].sum(), LAC["sdm"].sum()], [8, 16])
# Propositions : biais nul du SLX et sa variance ; parent commun
I = np.eye(48); h = np.random.default_rng(2); l, a, b, t = .45, 1.1, -.7, .4; x, e = h.normal(size=(2, 48)); u = np.linalg.solve(I - l * W, e); y = a + b * x + t * W @ x + u; egal(y, l * W @ y + (1 - l) * a + b * x + (t - l * b) * W @ x - l * t * W @ W @ x + e, 1e-12); t1 = t - l * b; egal(-l * t, -l * (t1 + l * b), 1e-12)
H = np.linalg.pinv(WX); V = np.linalg.inv(I - l * W); s = H @ (V @ h.normal(size=(48, 400000))); vr = np.diag(H @ V @ V.T @ H.T); assert (abs(s.mean(1)) < 5 * np.sqrt(vr / 4e5)).all(); egal(s.var(1) / vr, 1, .02)
# Application : ordre direct, indirect, total ; analphabétisme en positions 3 à 5
p, q = ETUDE["pme"], ETUDE["ind"]
egal([p["ex"][3:], p["e"][3:], p["m"][3:]], [[-.32, -.54, -.86], [-.32, -.53, -.85], [-.33, -.48, -.81]]); egal([p["sx"][3:], p["s"][3:]], [[.10, .16, .14], [.10, .16, .11]]); egal([q["ex"][3:], q["e"][3:], q["m"][3:]], [[-.69, -.68, -1.38], [-.66, -.77, -1.44], [-.65, -.92, -1.57]]); egal([q["sx"][3:], q["s"][3:]], [[.17, .27, .24], [.15, .27, .29]])
egal([p["aic"], q["aic"]], [[21.2, 21.4, 21.0], [73.1, 71.2, 71.8]], .051); egal([p["l"], q["l"], p["LRx"], q["LRx"]], [-.35, .36, 2.22, 3.29]); egal([p["G"], q["G"]], [[1.16, .68], [6.44, 7.04]]); egal([p["q"]["SDM"][3], p["q"]["SDEM"][3], q["q"]["SDM"][3], q["q"]["SDEM"][3]], [.62, .76, .09, .07])
egal([[CHOIX[n, v] for v in ("SDEM", "SDM")] for n in (48, 225, 625)], [[54, 67], [84, 91], [95, 99]], .51); egal([MONDE[n, v]["err"][:, 2] for n in (48, 625) for v in ("SDEM", "SDM")], [[.35, .46, .33], [.45, .47, .48], [.09, .18, .08], [.24, .11, .36]]); egal([MONDE[n, "SDEM"]["couv"][k][2] for n in (48, 625) for k in (0, 1)], [83, 90, 84, 95], .51); egal(MONDE[48, "SDM"]["vrai"][2], -1.8, 1e-9)
f = lambda w: [math.exp(TOT[nom.index(w)])] + [math.exp(v[nom.index(w)]) for v in DEC.values()]; egal([f(w) for w in ("Bejaia", "Tipaza", "Djelfa", "Tiaret")], [[2.07, .98, 1.44, 1.00, 1.47], [3.04, 1.09, 1.08, 1.08, 2.39], [.50, .67, .83, .99, .91], [.59, .80, .72, .98, 1.03]]); egal([100 * (v @ TOT) / (TOT @ TOT) for v in DEC.values()], [25, 31, 2, 42], .51)
# Corrigés 1, 3, 4
egal([4.5 / .6, 1 - 4.5 / 7.5], [7.5, .4], 1e-9); egal([-.85 - 2.02 * .11, -.85 + 2.02 * .11, -1.44 - 2.02 * .29, -1.44 + 2.02 * .29], [-1.07, -.63, -2.03, -.85]); egal(100 * (math.exp(-.85) - 1), -57, .5); egal([.67 * .83 * .99 * .91, .50 / .83], [.50, .60])
print("Tous les nombres du chapitre 7 d'ECO3 et de ses corrigés sont confirmés.")
