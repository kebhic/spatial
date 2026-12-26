"""Recalcule les nombres du chapitre 2 et de ses corrigés.   python volumes/ECO2/code/02-exercices.py"""
import contextlib, io, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("02.py")))
cont, norm, C, W, y, rang = (g[k] for k in ("contiguite", "normaliser", "C", "W", "y", "rang"))
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(g["W3"] @ g["y3"], [24.2, 21.55, 24.2]); egal(g["W5"] @ g["y5"], [22.325, 22.967, 23.3, 23.45, 22.933], 6e-4)
egal(W[[rang[c] for c in ("06", "10", "15", "19", "34")]] @ y, [22.08, 22.43, 21.70, 23.60, 23.98])
egal(norm(cont(4, [(0, 1), (1, 2), (2, 3)])) @ [8, 12, 4, 6], [12, 6, 9, 4])                              # 1
def grille(r, c, reine):                                                                                    # 4
    q = [(i, j) for i in range(r) for j in range(c)]
    return sum((abs(a[0] - b[0]) + abs(a[1] - b[1]) == 1) or (reine and abs(a[0] - b[0]) == abs(a[1] - b[1]) == 1) for k, a in enumerate(q) for b in q[k + 1:])
for r in range(1, 6):
    for c in range(1, 6): assert grille(r, c, 0) == 2*r*c - r - c and grille(r, c, 1) == 2*r*c - r - c + 2*(r-1)*(c-1)
egal([g["y3"].mean(), (g["W3"] @ g["y3"]).mean()], [22.43, 23.32]); egal(g["W3"].sum(0), [.5, 2, .5])       # 5
A = norm(cont(5, [(i, (i + 1) % 5) for i in range(5)])); egal(A, A.T); egal((A @ A)[0], [.5, 0, .25, .25, 0])  # 6
def moran(W): z = y - y.mean(); return z @ W @ z / (z @ z)                                                  # 7
C2 = C.copy(); o, m = rang["31"], rang["27"]; C2[o, m] = C2[m, o] = 0; W2 = norm(C2)
egal([(W @ y)[o], (W2 @ y)[o], (W @ y)[m], (W2 @ y)[m]], [24.90, 22.90, 25.45, 28.80]); egal([moran(W), moran(W2)], [.265, .293], 6e-4)
egal(sorted(np.linalg.eigvals(g["W3"]).real), [-1, 0, 1])                                                  # 8
for M in (g["W5"], W): v = np.linalg.eigvals(M); assert abs(v.imag).max() < 1e-9 and abs(v).max() < 1 + 1e-9
print("Tous les nombres du chapitre 2 et de ses corrigés sont confirmés.")
