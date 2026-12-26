"""Recalcule les nombres du chapitre 5 et de ses corrigés.   python volumes/ECO1/code/05-exercices.py"""
import contextlib, csv, io, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("05.py")))
LAC, R1, R2, S, CO, T2, SIM, REM, W, X1, X2, a1, ana, urb, d0, pas, P, moran, mco, pop, code = (g[q] for q in "LAC R1 R2 S CO T2 SIM REM W X1 X2 a1 ana urb d0 pas P moran mco pop code".split()); y = g["g"]
def egal(a, b, tol=6e-4): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(LAC["regroupées"][1], [12, 15, 12, 8, 5, 8]); egal(LAC["regroupées"][0], [0, 1, 0, 0, -1, 0]); egal([LAC[k][2] for k in LAC], [3, -1]); egal([LAC[k][3] for k in LAC], [1 / 3, -1])
# Propositions 4.1 à 4.4
n = 48; I = np.eye(n); un = np.ones(n); x = (ana - ana.mean()) / ana.std(); b = lambda v: x @ v / (x @ x); egal(b(2 * x + 3 * W @ x), 2 + 3 * a1(ana), 1e-9)
V = np.linalg.inv(I - .5 * W); egal(b(V @ x), 1 + sum(.5 ** k * (x @ np.linalg.matrix_power(W, k) @ x) / (x @ x) for k in range(1, 60)), 1e-9)
O = V @ V.T; X = np.column_stack([un, x]); G = np.linalg.inv(X.T @ np.linalg.inv(O) @ X); vb = x @ O @ x / (x @ x) ** 2; assert G[1, 1] < vb; h = np.random.default_rng(1); egal((x @ (V @ h.normal(size=(n, 200000))) / n).var() / vb, 1, .02)
# Application
egal([y.min(), y.max()], [3.1, 9.3], .05); egal([P["2003-12"].sum(), P["2022-12"].sum()], [207949, 762378]); egal([R1[0][1], R1[1][1], R2[0][1], R2[1][1]], [-.95, .53, -1.71, .55], 5.1e-3); egal([R2[0][2], R2[1][2]], [-.114, .038]); egal([R1[0][1] / R1[1][1], R2[0][1] / R2[1][1], R2[0][2] / R2[1][2]], [-1.8, -3.1, -3.0], .05)
r2 = lambda e: 1 - e @ e / ((y - y.mean()) ** 2).sum(); egal([r2(R1[2]), r2(R2[2])], [.06, .22], 5e-3); egal([moran(X1, R1[2])[0], T2[0]], [.31, .19], 5e-3); egal(T2[1], 2.45, 5e-3); egal(pas, -6.73, 5e-3); egal(R1[0][1], R2[0][1] + R2[0][2] * pas, 1e-9); egal([a1(ana), a1(d0), a1(urb)], [.265, .19, .047], 5e-3)
egal([S[1], S[2][1], S[3][1], S[2][2], S[3][2]], [.35, -1.51, .52, -.084, .037], 5e-3); egal([S[2][2] / S[3][2], S[2][1] / S[3][1], R2[0][1] / CO[1], R2[0][2] / CO[2]], [-2.3, -2.9, -2.8, -3.6], .05); egal([CO[1], CO[2]], [.61, .031], 5e-3); egal(1 - S[2][2] / R2[0][2], .26, 6e-3); egal([1.509 * np.log(2), 10 * .084], [1.05, .84], 5e-3)
u, a = (np.array([SIM[v, m] for m in ("aucune dépendance", "X oublié (1)", "y oublié (0,5)", "erreurs (0,5)", "erreurs (0,8)")]) for v in ("urbanisation", "analphabétisme")); egal(u[:, 0], [1, 1.05, 1.10, 1, 1], 6e-3); egal(a[:, 0], [1, 1.26, 1.24, 1, 1], 6e-3); egal(u[:, 3], [5, 4, 9, 6, 8], .6); egal(a[:, 3], [5, 35, 32, 10, 12], .6)
egal(REM[.5][:3], [10, 14, 8], .6); egal(REM[.8][:3], [12, 15, 7], .6); egal(REM[.8][3:], [.27, .17], 6e-3)
# Corrigés
W4 = np.array([[0, 1, 0, 1], [1, 0, 1, 0], [0, 1, 0, 1], [1, 0, 1, 0]]) / 2
for v, wx, yy, p in (([1, 1, -1, -1], 0, [24, 24, 16, 16], 4), ([1, -1, 1, -1], [-1, 1, -1, 1], [18, 22, 18, 22], -2)): v = np.array(v, float); z = 20 + 4 * v + 6 * W4 @ v; egal(W4 @ v, wx); egal(z, yy); egal(v @ z / 4, p)          # 1
egal(-.768 / .114, -6.7, .05); egal([-.084 - 1.96 * .037, -.084 + 1.96 * .037], [-.157, -.011])                                          # 3, 5
p6 = np.array([float(r["pme"]) for r in csv.DictReader(open("donnees/pme/pme_48.csv", encoding="utf8")) if r["periode"] == "2006-12"]); q = mco(X2, 100 * np.log(P["2022-12"] / p6) / 16); print("croissance depuis 2006 :", q[0][1:], q[1][1:]); egal([q[0][1], q[1][1]], [-1.54, .55], 5e-3)     # 8
print("Tous les nombres du chapitre 5 et de ses corrigés sont confirmés.")
