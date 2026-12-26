"""Recalcule les nombres du chapitre 3 d'ECO3 et de ses corrigés.   python volumes/ECO3/code/03-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("03.py"))); s2 = runpy.run_path(str(Path(__file__).with_name("02.py")))
R4, V4, V, W, om, rho, b, S, K, EFF, RAP, mor, PM, CER, CSLX, DEUX, SDM, MONDE, r, COUV, bx, nom, trV = (g[q] for q in "R4 V4 V W om rho b S K EFF RAP mor PM CER CSLX DEUX SDM MONDE r COUV bx nom trV".split())
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
v = np.array([6., 0, 0, 0]); VAG = []
for _ in range(4): VAG.append(v); v = .5 * R4 @ v
egal(VAG, [[6, 0, 0, 0], [0, 1.5, 0, 1.5], [.75, 0, .75, 0], [0, .375, 0, .375]]); egal(6 * V4[:, 0], [7, 2, 1, 2], 1e-9); egal(np.trace(V4) / 4, 7 / 6, 1e-9); egal((V4.sum() - np.trace(V4)) / np.trace(V4), 5 / 7, 1e-9)
# Propositions : diagonale, déterminant, proportion
assert (np.diag(V) >= 1).all() and abs(om).max() < 1 + 1e-9; egal(np.linalg.slogdet(np.eye(48) - rho * W)[1], np.log(1 - rho * om).sum(), 1e-9); egal(np.trace(V) / 48, trV(rho), 1e-9); egal([EFF[q]["indirect"] / EFF[q]["direct"] for q in EFF], RAP, 1e-9)
# Application
egal([rho, S[3], b[2], b[1]], [.52, .14, -.63, -.03]); a, u = EFF["analphabétisme"], EFF["urbanisation"]; egal([a["direct"], a["indirect"], a["total"], u["direct"], u["indirect"], u["total"]], [-.68, -.64, -1.32, -.04, -.03, -.07]); egal([*a["idir"], *a["iind"], *a["itot"]], [-.99, -.39, -1.96, -.22, -2.79, -.72], .011); egal([*u["idir"], *u["iind"], *u["itot"]], [-.15, .08, -.22, .11, -.35, .19], .011)
pc = lambda z: 100 * (1 - math.exp(z / 10)); egal([pc(a["total"]), pc(-.72), pc(-2.79)], [12.4, 6.9, 24.3], .06); w = 100 * (np.diag(V) - 1); egal([trV(rho), w.min(), w.max()], [1.08, 5, 11], .5); assert nom[w.argmin()] == "Laghouat" and nom[w.argmax()] == "Guelma"; egal([mor, PM], [-.05, .63])
egal(CER, [51, 35, 11, 3], .5); egal(CSLX, [50, 50, 0, 0], .5); egal(sum(CER[:3]), 97, .5); egal(DEUX, [.30, .32, -.13]); egal(s2["EFF"]["urbanisation"][4], -.44)
egal([RAP, bx[4] / bx[2], bx[3] / bx[1], SDM["analphabétisme"][1] / SDM["analphabétisme"][0], SDM["urbanisation"][1] / SDM["urbanisation"][0]], [.95, .99, 4.89, 1.42, 6.90])
egal(MONDE["analphabétisme"], [-.7, -.7, -.85, -.18, -.70, -.70, -.70, -.67]); egal(MONDE["urbanisation"], [-.3, 0, -.32, -.07, -.30, 0, -.30, 0]); egal(r.mean(), .44); egal(COUV, [85, 92], .6)
# Corrigés
egal(6 * (V4[:, 0] + V4[:, 2]), [8, 4, 8, 4], 1e-9); t = [.15 ** 2 / .48 ** 2, .63 ** 2 * .14 ** 2 / .48 ** 4, -2 * .63 * .34 * .15 * .14 / .48 ** 3]; egal(t, [.098, .147, -.081], 1e-3); egal([sum(t), math.sqrt(sum(t)), a["se"], K[2, 3] / S[2] / S[3]], [.163, .40, .40, .34])                       # 1, 3
f = lambda q: .5 * (1 + 1 / (1 - q * q)); egal(f(.5), 7 / 6, 1e-9); egal((1 - .9999) * f(.9999), .25, 1e-3); egal([2 / .2, 2 / .3, 2 / .1], [10, 6.7, 20], .05); egal(sorted(np.linalg.eigvals(R4).real), [-1, 0, 0, 1], 1e-9); egal(1 / (1 - 1.2), -5, 1e-9)                     # 4, 5, 6
egal([.07 / .32, .18 / .85], .21, .012); egal([.13 / 2.8, .32 / .13 * 2.8], [.046, 6.9], .01); egal(48 * 6.9 ** 2, 2300, 20)                                                      # 7, 8
print("Tous les nombres du chapitre 3 d'ECO3 et de ses corrigés sont confirmés.")
