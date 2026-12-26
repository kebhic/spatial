"""Recalcule les nombres du chapitre 3 et de ses corrigés.   python volumes/ECO1/code/03-exercices.py"""
import contextlib, io, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("03.py")))
W3, V3, CHOC, RES, TEST, EFF, IMP, SIM, W, C, code, vois, ailleurs, k = (g[q] for q in ("W3", "V3", "CHOC", "RES", "TEST", "EFF", "IMP", "SIM", "W", "C", "code", "vois", "ailleurs", "k"))
def egal(a, b, tol=6e-4): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# Trois villes
egal(CHOC["y"], [[7, 2, 1]] * 2); egal(CHOC["X"], [[6, 2, 0], [6, 0, 0]]); egal(CHOC["erreurs"], [[6, 0, 0], [7, 2, 1]]); v = np.array([6., 0, 0])
for l in ([6, 0, 0], [0, 1.5, 0], [.75, 0, .75], [0, .375, 0], [.1875, 0, .1875]): egal(v, l); v = .5 * W3 @ v
un = np.ones(3); egal(6 * V3 @ un, 12); egal(6 * un + 4 * W3 @ un, 10)
# Propositions, vérifiées sur les 48 wilayas
n = 48; I = np.eye(n); V = np.linalg.inv(I - .6 * W); S = sum(.6 ** q * np.linalg.matrix_power(W, q) for q in range(80)); egal(V, S, 1e-9); egal(V.sum(1), 1 / .4, 1e-9)
h = np.random.default_rng(1); x, e = h.normal(size=(2, n)); ys = 2 + 3 * x + V @ e; egal(ys, .6 * W @ ys + .4 * 2 + 3 * x - 1.8 * W @ x + e, 1e-9)
u = g["un"]; a, b = g["ajuste"](u, g["y"], "y"), g["ajuste"](u, g["y"], "e"); egal([a[0], a[1]], [b[0], b[1]], 1e-4); egal(a[2][0], (1 - b[1]) * b[2][0], 1e-2)
# Application
for m, l in {"aucun canal (MCO)": (292.6, 0, -.196, 0, -.196), "X (SLX)": (294.5, 0, -.195, -.023, -.217), "y (SAR)": (286.3, .491, -.183, 0, -.361), "erreurs (SEM)": (286.5, .496, -.181, 0, -.181), "y et X (SDM)": (288.2, .505, -.185, .038, -.296)}.items():
    r = RES["sans zones", m]; egal(r[1], l[0], .051); egal(r[2:], l[1:])
egal([q[1] for q in TEST.values()], [.004, .82, .005, .68, .55], 5e-3); egal([RES["avec zones", m][2] for m in ("y (SAR)", "erreurs (SEM)")], [.31, .43], 5e-3); assert abs(RES["avec zones", "y (SAR)"][1] - RES["avec zones", "erreurs (SEM)"][1]) < .3
X = np.column_stack([np.ones(n), g["u"], W @ g["u"]]); r = g["y"] - X @ np.linalg.lstsq(X, g["y"], rcond=None)[0]; egal(np.sqrt(r @ r / 45 * np.linalg.inv(X.T @ X)[2, 2]), .104)
assert code[k] == "17" and vois.sum() == 8; egal([(EFF[c][k], EFF[c][vois].mean(), EFF[c][ailleurs].mean()) for c in ("y", "X", "erreurs")], [(-1.94, -.21, -.02), (-1.95, -.04, 0), (-1.81, 0, 0)], 5.1e-3); egal([IMP[0], IMP[1] - IMP[0]], [-.196, -.165])
egal([SIM[c] for c in ("y", "X", "erreurs")], [(66, 19, 15), (4, 94, 2), (24, 14, 61)], .55); assert 100 - SIM["y"][0] > 33.4 and 100 - SIM["erreurs"][2] > 33.4
# Corrigés
egal(6 * V3, [[7, 4, 1], [2, 8, 2], [1, 4, 7]]); b = np.array([0, 1, 0]); egal(6 * V3 @ b, [4, 8, 4]); egal(6 * b + 4 * W3 @ b, [4, 6, 4])                      # 1
egal([-.183 / .509, -.183 * 1.491, 1 - .491 ** 2], [-.360, -.273, .76], 1.1e-3)                                                                                   # 3
N = np.linalg.inv(np.eye(3) + .5 * W3); egal(N, np.eye(3) - 2 / 3 * W3 + W3 @ W3 / 3); egal(6 * N[:, 0], [7, -2, 1]); egal(6 * N.sum(1), 4)                        # 4
L = {m: RES["sans zones", m][0] for _, m in RES}; egal([L[m] for m in ("aucun canal (MCO)", "X (SLX)", "y (SAR)", "erreurs (SEM)", "y et X (SDM)")], [-143.28, -143.26, -139.17, -139.27, -139.08], .0051); egal([2 * 4.11, 2 * 4.01, 2 * 4.18], [8.2, 8.0, 8.4], .05)   # 5
R = RES["sans zones", "y et X (SDM)"]; egal((R[3] + R[4]) / (1 - R[2]), R[5]); egal(IMP[0] / RES["sans zones", "y (SAR)"][3], 1.07, 5e-3)                             # 6, 7
print("Tous les nombres du chapitre 3 et de ses corrigés sont confirmés.")
