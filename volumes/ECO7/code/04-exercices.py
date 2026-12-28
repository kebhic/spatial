"""Recalcule les nombres du chapitre 4 d'ECO7 et de ses corrigés.   python volumes/ECO7/code/04-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("04.py")))
tare, F3, S3, NS, Q4, ALG, GR, SIM, REG, RES, IN, sar, C, h = (g[q] for q in "tare F3 S3 NS Q4 ALG GR SIM REG RES IN sar C h".split())
def egal(a, b, tol=5.1e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# À la main
egal(F3.mean(1), [5, 12, 20]); egal([S3, S3 / 6, S3 / 3], [12, 2, 4]); egal((Q4.sum() - Q4) / 3, [-1, -.33, .33, 1]); egal([NS[N, T] for N in (10, 100, 1000) for T in (2, 5, 20)], [.5, .8, .95] * 3, .02)
# Propositions
N, W = 48, ALG.W; M = np.eye(N) - 1 / N; egal([np.trace(M @ W), np.trace(M)], [-1, 47], 1e-9); F = np.linalg.qr(np.column_stack([np.ones(N), np.eye(N)[:, 1:]]))[0][:, 1:]; Wt = F.T @ W @ F
for r in (-.4, .2, .7): egal(np.linalg.det(np.eye(N) - r * W), (1 - r) * np.linalg.det(np.eye(N - 1) - r * Wt), 1e-9)
y = h.normal(size=(4, N)); egal(F.T @ W @ y[0], Wt @ F.T @ y[0], 1e-9); Ft = np.linalg.qr(np.column_stack([np.ones(4), np.eye(4)[:, 1:]]))[0][:, 1:]; z = Ft.T @ y @ F; v = z @ Wt.T; a, b = tare(y), tare(y @ W.T)
for r in (-.3, .5): egal(((z - r * v) ** 2).sum(), ((a - r * b) ** 2).sum(), 1e-9)
u = Ft.T @ y; c, d = y - y.mean(0), (y - y.mean(0)) @ W.T
for r in (-.3, .5): egal(((u - r * u @ W.T) ** 2).sum(), ((c - r * d) ** 2).sum(), 1e-9)          # effets de territoire seuls : même S, donc même sommet
A = np.zeros((20, 20)); i = np.arange(20)
for k in (1, 2): A[i, (i + k) % 20] = A[i, (i - k) % 20] = 1
egal(g["Carte"](A).regle, -4 / 40, 1e-9); egal(ALG.regle, -.05); egal(C.sum(1).mean(), 4.9, .051)
# Tableaux
q = [SIM[.3, T] for T in (2, 5, 11, 40)]; egal([s["direct"][0] for s in q], [.22, .24, .24, .24]); egal([s["corr"][0] for s in q], [.27, .29, .30, .30]); egal([s["direct"][3] for s in q], [.48, .78, .89, .96], 6e-3); egal([s["corr"][3] for s in q], [.98, .99, 1, 1], 6e-3); egal([100 * s["direct"][2] for s in q], [80, 87, 84, 57], .6); egal([100 * s["corr"][2] for s in q], [95, 95, 95, 93], .6); egal([100 * SIM[0, T]["direct"][1] for T in (2, 5, 11, 40)], [18, 10, 14, 30], .6); egal([100 * SIM[0, T]["corr"][1] for T in (2, 5, 11, 40)], 5, .6)
for n, t in {"Algérie": (48, -.05, -.06, 0, 11), "Nord": (25, -.07, -.09, -.01, 15), "Hauts Plateaux": (14, -.10, -.13, -.01, 16), "Sud": (9, -.15, -.23, -.02, 25), "grille de 225": (225, -.01, -.01, 0, 9)}.items(): R = REG[n]; egal([R[0], R[2], R[3], R[4]], t[:4], 6e-3); egal(R[5], t[4], .6)
for n, t in {"PME, avec ANSEJ": ((.17, .05, .29), (.22, .09, .35)), "PME, 20 ans": ((.33, .25, .41), (.38, .30, .46)), "crédits d'eau": ((-.17, -.29, -.04), (-.12, -.25, .02))}.items(): egal([(s["r"], s["a"], s["c"]) for s in RES[n]], t, 6e-3)
p = RES["PME, avec ANSEJ"]; egal([1 / (1 - s["r"]) for s in p], [1.21, 1.29]); egal([s["b"] for s in p], [-.076, -.075], 6e-4); egal([100 * IN["corr"][1], 100 * IN["direct"][1]], [33, 39], .6); assert abs(IN["corr"][0]) < .01 and RES["crédits d'eau"][0]["LR"] > 3.84 > RES["crédits d'eau"][1]["LR"]
# Corrigés
B = np.array([[1, 2, 6], [10, 14, 15.]]); s = ((B - B.mean(1, keepdims=True)) ** 2).sum(); egal([*B.mean(1), s, s / 6, s / 4], [3, 13, 28, 4.67, 7]); egal([-4.9 / 96, -6 / 3082, -10 / 96, -5 / 40], [-.05, -.002, -.10, -.125]); egal([math.sqrt(.48), 2.4 * math.sqrt(.48)], [.69, 1.66]); egal(REG["Sud"][3], -.23)
print("Tous les nombres du chapitre 4 d'ECO7 et de ses corrigés sont confirmés.")
