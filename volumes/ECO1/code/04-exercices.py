"""Recalcule les nombres du chapitre 4 et de ses corrigés.   python volumes/ECO1/code/04-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("04.py")))
EST, F, TAILLE, TOURS, W, om, pente = (g[q] for q in ("EST", "F", "TAILLE", "TOURS", "W", "om", "pente"))
def egal(a, b, tol=6e-4): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
S = lambda a, b, r=.5: np.linalg.solve([[1, -r], [-r, 1]], [a, b]); p = lambda r: 2 * r / (1 + r * r)
egal(S(3, 6), [8, 10]); egal(S(6, 6), [12, 12]); egal(TOURS[:3], [(11, 11.5), (11.75, 11.875), (11.9375, 11.96875)], 1e-9); egal([p(.5), pente], .8, 3e-3)
# Propositions, vérifiées sur les 48 wilayas par simulation
n = 48; I = np.eye(n); r = .5; V = np.linalg.inv(I - r * W); h = np.random.default_rng(1); E = h.normal(size=(n, 200000)); Y = V @ (2 + 1.5 * h.normal(size=(n, 1)) + E); egal((E * (W @ Y)).sum(0).mean() / np.trace(W @ V), 1, .02); assert np.trace(W @ V) > 0
egal(np.linalg.slogdet(I - r * W), [1, np.log(1 - r * om).sum()], 1e-9); x = h.normal(size=n); egal(W @ V @ (2 + 3 * x), 2 / (1 - r) + 3 * sum(r ** k * np.linalg.matrix_power(W, k + 1) @ x for k in range(60)), 1e-9)
# Application
egal([EST[k] [0] for k in EST], [.755, .537, .491]); egal([EST[k][1] for k in EST], [.203, .720, .153]); egal([EST[k][2] for k in EST], [-.177, -.182, -.183]); egal([EST[k][2] / (1 - EST[k][0]) for k in EST], [-.723, -.394, -.361]); egal(F, 1.96, 5e-3); egal([1 / .245, 1 / .509], [4.1, 2.0], .05)
egal([EST["deux étapes"][0] - 2.01 * EST["deux étapes"][1], EST["deux étapes"][0] + 2.01 * EST["deux étapes"][1]], [-.91, 1.99], 6e-3)
egal([TAILLE[k] for k in (49, 196, 784)], [(.67, .52, .46), (.67, .51, .49), (.69, .50, .50)], 5.5e-3)
# Corrigés
egal(S(4, 1), [6, 4]); egal(S(4, 4), [8, 8])                                                                                             # 1
egal([p(.2), p(1 / 3), p(-.5)], [.385, .6, -.8]); egal([2 / 1.04, 1.8, 1.6], [1.92, 2 / (1 + 1 / 9), 2 / 1.25], 5e-3)                       # 3
q = lambda r: (1 - math.sqrt(1 - r * r)) / r; egal([q(.8), q(.6)], [.5, 1 / 3])                                                             # 4
egal([2.01 * .72, .537 - 1.447, .537 + 1.447], [1.447, -.91, 1.984]); egal([1.96 * .153, .491 - .3, .491 + .3, -.183 / .809, -.183 / .209], [.3, .19, .79, -.23, -.88], 5e-3)   # 5
T = np.tril(h.random((6, 6)), -1); T[1:] /= T[1:].sum(1, keepdims=True); egal([np.trace(T @ np.linalg.inv(np.eye(6) - .5 * T)), np.linalg.det(np.eye(6) - .5 * T)], [0, 1], 1e-9)   # 6
W3 = np.array([[0, 1, 0], [.5, 0, .5], [0, 1, 0]]); egal(np.diag(W3 @ np.linalg.inv(np.eye(3) - .5 * W3)), [1 / 3, 2 / 3, 1 / 3])             # 7
print("Tous les nombres du chapitre 4 et de ses corrigés sont confirmés.")
