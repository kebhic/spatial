"""Recalcule les nombres du chapitre 5 d'ECO7 et de ses corrigés.   python volumes/ECO7/code/05-exercices.py"""
import contextlib, io, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("05.py")))
tare, x4, v4, y4, N4, K4, W4, MOD, LR, EFF, HOR, PV, FAU, ROB, DEM, sx, sv, W, N, C, effets, h = (g[q] for q in "tare x4 v4 y4 N4 K4 W4 MOD LR EFF HOR PV FAU ROB DEM sx sv W N C effets h".split())
def egal(a, b, tol=5.1e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# À la main
egal(v4, [0, 3, 0, 2]); egal(y4, [9, 4, 5, 3]); egal([N4, K4, -7.5 / 11], [1.32, -.68, -.68]); c = lambda z: z - z.mean(); egal([c(x4) @ c(v4), c(x4) @ c(x4)], [-7.5, 11])
# Propositions
egal(effets(.25, .1, .2)[2], .4, 1e-9); egal(effets(.25, .1, -.025), [.1, 0, .1], 1e-9); T = 7; t = np.arange(T); G, m = h.normal(size=(2, N)); y, z = np.outer(t, G) + h.normal(size=N), np.outer(t, m); egal(tare(np.outer(t, G)), np.outer(t - t.mean(), G - G.mean()), 1e-9); p = lambda y: (tare(y) * tare(z)).sum() / (tare(z) ** 2).sum(); egal(p(y), c(G) @ c(m) / (c(m) @ c(m)), 1e-9); egal(p(np.outer(t - 3, G)), p(y), 1e-9)
egal([sx, sv, .44 / C.sum(1).mean() ** .5], [.44, .20, .20])
# Tableaux
e, a = MOD["eau"], MOD["ansej"]; egal([e["SAR"]["b"][0], e["SDM"]["b"][0], a["SAR"]["b"][0], a["SDM"]["b"][0], a["SDM"]["b"][1]], [0, 0, -.07, -.06, -.07]); egal([e["SAR"]["se"][0], e["SDM"]["se"][0], a["SAR"]["se"][0], a["SDM"]["se"][0], a["SDM"]["se"][1]], [.01, .01, .06, .06, .09]); egal([e["SDM"]["b"][1], e["SDM"]["se"][1]], [.061, .024], 6e-4); egal(e["SDM"]["b"][1] / e["SDM"]["se"][1], 2.5, .051); egal([q["r"] for q in (e["SAR"], e["SDM"], a["SAR"], a["SDM"])], [.28, .25, .22, .21], 6e-3)
egal([LR["eau"][k] for k in ("SAR", "SLX", "SEM")], [15.3, 17.2, 14.8], .051); egal([LR["ansej"][k] for k in ("SAR", "SLX", "SEM")], [3.8, 10.3, 5.8], .051)
egal(EFF["SAR"].T, [(-.02, -.27, .21), (-.01, -.10, .08), (-.03, -.37, .28)], 6e-3); egal(EFF["SDM"].T, [(.06, -.16, .26), (.79, .21, 1.40), (.85, .23, 1.51)], 6e-3)
H = {-3: (.081, .024, 3.4), -2: (.084, .026, 3.2), -1: (.075, .025, 3.0), 0: (.069, .024, 2.8), 1: (.072, .026, 2.8), 2: (.067, .029, 2.3), 3: (.057, .029, 1.9)}
for k, v in H.items(): b, s = HOR[k]["b"][1], HOR[k]["se"][1]; egal([b, s], v[:2], 6e-4); egal(b / s, v[2], .051)
egal([PV, FAU], [5.3, 14], .51); egal(PV, 5.3, .051)
for k, v in {"base": (.069, .024, 2.8), "zones": (.070, .026, 2.7), "tendances": (.016, .015, 1.1), "différences": (-.001, .009, -.1)}.items(): b, s = ROB[k][0][1], ROB[k][1][1]; egal([b, s], v[:2], 6e-4); egal(b / s, v[2], .051)
egal([np.corrcoef(DEM[k], DEM["PME"])[0, 1] for k in ("voisines", "moi")], [.26, -.04])
HP, PP = g["HP"], g["PP"]; egal([HP[k][0][1] for k in range(-3, 4)], [.005, .017, .015, .016, .030, .028, .022], 6e-4); egal([HP[k][0][1] / HP[k][1][1] for k in range(-3, 4)], [.4, 1.2, 1.1, 1.1, 2.2, 1.9, 1.3], .055); egal(PP, 13, .51)
# Corrigés
x = np.array([2, 0, 0, 4.]); egal(W4 @ x, [0, 1, 2, 0]); egal(3 * x + 2 * W4 @ x, [6, 2, 4, 12]); egal([.3 / .75, .075 / .75, .063 / .75], [.40, .10, .084])
print("Tous les nombres du chapitre 5 d'ECO7 et de ses corrigés sont confirmés.")
