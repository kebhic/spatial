"""Recalcule les nombres du chapitre 5 d'ECO3 et de ses corrigés.   python volumes/ECO3/code/05-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("05.py")))
MA4, AR4, S4, T4, W, C, PAS, ETUDE, FAUTE, CHOC, PUISS, BORD, filtre, pme, XU = (g[q] for q in "MA4 AR4 S4 T4 W C PAS ETUDE FAUTE CHOC PUISS BORD filtre pme XU".split())
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(MA4 @ [4, 0, 0, 0], [4, 1, 0, 0], 1e-9); egal(AR4 @ [4, 0, 0, 0], [4.62, 1.24, .36, .18]); egal(S4[0, 2:], [.125, 0], 1e-9)
# Propositions : portée, même dérivée en 0, explosion
B = np.eye(48) + .55 * W; O = B @ B.T; assert abs(O[PAS >= 3]).max() < 1e-12 and (O[PAS == 2] > 0).all() and (PAS < 48).all()
z = 1e-6; I = np.eye(48)
for m in ("SMA", "SEM"): A = np.linalg.inv(filtre(W, z, m)); D = np.linalg.inv(filtre(W, -z, m)); egal((A @ A.T - D @ D.T) / (2 * z), W + W.T, 1e-6)
egal(np.trace((W + W.T) @ (W + W.T)) / 2, np.trace(W @ W + W.T @ W), 1e-9); assert abs(np.trace(W)) < 1e-12
egal(BORD[4][0] - BORD[3][0], 2 * math.log(10), .05); egal(BORD[4][1], BORD[3][1], .1); s = ETUDE["pme"]["SMA"]["L0"]; assert -6 - (s - BORD[4][0]) / math.log(10) < -24
# Application
i, p, q = (ETUDE[k] for k in ("ind", "pme", "pme2")); egal([i["LM"], p["LM"], q["LM"]], [5.65, 11.14, .03]); egal([math.erfc(math.sqrt(e["LM"] / 2)) for e in (i, p, q)], [.017, .001, .87])
egal([e[m]["l"] for m in ("SMA", "SEM") for e in (i, p, q)], [.54, .55, .05, .58, .59, .11]); egal([i["LR"], p["LR"], q["LR"]], [2.12, 2.40, .04]); egal([100 * e[m]["p"] for e in (i, p) for m in ("SMA", "SEM")], [2.1, 13.5, 1.5, 12.9], .06)
egal([i["SMA"]["b"][2], i["SEM"]["b"][2]], [-.62, -.57]); egal([p["cor"][0], p["SMA"]["cor"][0], p["SEM"]["cor"][0], p["cor"][3]], [.33, .17, .26, -.23]); assert all(p["cor"][3] < p[m]["bande"][0, 3] for m in ("SMA", "SEM"))
egal([p["SMA"]["bon0"], p["SMA"]["bon"], p["SEM"]["bon0"], p["SEM"]["bon"]], [75, 65, 47, 59], .51); egal([PUISS[n] for n in (49, 225, 625)], [[75, 62], [90, 83], [96, 95]], .6); assert min(PUISS[1521]) > 99
egal([FAUTE[k] for k in (("SMA", "SMA"), ("SMA", "SEM"), ("SEM", "SMA"), ("SEM", "SEM"))], [[.08, .037, 94], [.08, .037, 95], [.08, .036, 94], [.08, .036, 94]], .51); egal([v[:2] for v in FAUTE.values()], [[.08, .037], [.08, .037], [.08, .036], [.08, .036]], 6e-4)
for w, t in (("Bejaia", (63, 5, 141, 14)), ("Djelfa", (75, 8, 202, 35)), ("Tindouf", (25, 2, 57, 8))): a, b = CHOC[w, "SMA"], CHOC[w, "SEM"]; egal([a[1], a[2], b[1], b[3]], t, .51); assert b[2] == 47 and b[1] > 2 * a[1]
# Corrigés 1, 4, 5, 7
egal(MA4 @ [0, 4, 0, 0], [2, 4, 1, 0], 1e-9); egal([1.1, 1 / .9, 1.55, 1 / .45], [1.10, 1.11, 1.55, 2.22]); egal(1 / .45 - 1.55, .55 ** 2 / .45, 1e-9)
n = 40; K = .5 * (np.roll(np.eye(n), 1, 0) + np.roll(np.eye(n), -1, 0)); M = np.eye(n) + .7 * K; M = M @ M.T; egal(M[0, 1] / M[0, 0], .7 / (1 + .245), 1e-9); egal(1 / 1.5, .67)
E = np.array([[0, 1.], [1, 0]]); y = np.array([3., 1.]); X = np.ones((2, 1)); R = []
for l in (-.9, -.3, .2, .8): A = np.linalg.inv(np.eye(2) + l * E); Z = A @ X; e = A @ y; e -= Z @ np.linalg.lstsq(Z, e, rcond=None)[0]; L = -math.log(1 - l * l); R.append((L - math.log(e @ e) - math.log(1 - l) + math.log(1 + l), L - .5 * math.log((Z.T @ Z).item()) - .5 * math.log(e @ e)))
egal(np.ptp(R, axis=0), [0, 0], 1e-9)
print("Tous les nombres du chapitre 5 d'ECO3 et de ses corrigés sont confirmés.")
