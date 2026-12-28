"""Recalcule les nombres du chapitre 1 d'ECO7 et de ses corrigés.   python volumes/ECO7/code/01-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("01.py")))
parts, etages, pente, moran, PAN, ETA, MOR, ET, PE, PEN, RT, W, N, pop, PME = (g[q] for q in "parts etages pente moran PAN ETA MOR ET PE PEN RT W N pop PME".split())
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal([g["B2"], g["W2"], g["P2"], g["po"]], [1, -1, .714, .857], 6e-4)
# Propositions
for L in PAN.values():
    m, a, b, e = parts(L); egal(e.sum(0), 0, 1e-9); egal(e.sum(1), 0, 1e-9); egal(((L - m) ** 2).sum(), len(L) * a @ a + N * b @ b + (e ** 2).sum(), 1e-6)
egal(g["px"] @ [PEN["entre"], PEN["annees"], PEN["reste"]], PEN["tout"], 1e-9)
h = np.random.default_rng(0); T, r = 8, .6; x = h.normal(size=30); x -= x.mean(); S = np.kron(np.eye(30), (1 - r) * np.eye(T) + r); X = np.repeat(x, T); egal(X @ S @ X / (X @ X), 1 + (T - 1) * r, 1e-9)
y = h.normal(size=(5, N)); egal((y - y.mean(0)) @ W.T, y @ W.T - (y @ W.T).mean(0), 1e-9); assert abs((y - y.mean(1, keepdims=True)) @ W.T - (y @ W.T - (y @ W.T).mean(1, keepdims=True))).max() > .01          # le piège de l'exercice 7
# Tableaux
egal(100 * ETA["PME"], [46, 51, 3], .51); egal(100 * ETA["eau"], [51, 6, 44], .51); egal([1000 * PME[t].sum() / pop.sum() for t in (0, -1)], [6, 22], .51)
for k, v in (("PME", (.25, .16, .07)), ("eau", (.23, -.07, -.02))): egal([moran(ET[k][1]), np.mean([moran(z) for z in ET[k][3]]), np.mean([moran(z) for z in np.diff(PAN[k], axis=0)])], v)
egal([PE[0, 2], PE[-1, 2], RT[0], RT[-1], g["ENS"]], [-.26, -.48, .38, .25, .32]); egal([PEN["entre"], PEN["annees"], PEN["reste"], PEN["tout"]], [.32, .46, 0, .19]); egal(100 * g["px"], [51, 6, 44], .51)
egal([g["b0"], g["s1"], g["s2"]], [-.39, .019, .054], 1.5e-3); r = g["r"]; egal(r, .90); egal(960 / (1 + 19 * .9), 53, .51); egal([g["s2"] / g["s1"], math.sqrt(1 + 19 * r)], [2.9, 4.3], .051); egal(g["PLA"], [66, 7], .6)
assert np.corrcoef(PME[0], PME[-1])[0, 1] > .9
# Corrigés
L = np.array([[2, 6], [4, 12.]]); m, a, b, e = parts(L); egal(m, 6); egal(a, [-3, 3]); egal(b, [-2, 2]); egal(e, [[1, -1], [-1, 1]]); egal(100 * etages(L), [64, 29, 7], .51); egal([5.5 ** .5, 500 / 5.5, 1000 / 10.5], [2.35, 91, 95], .3)
egal(.51 * .32 + .06 * .46, .19); T = 4; J = np.full((T, T), 1 / T); Q = np.eye(T) - J; egal(np.kron(Q, np.eye(N)) @ np.kron(np.eye(T), W), np.kron(np.eye(T), W) @ np.kron(Q, np.eye(N)), 1e-9); egal([(1 + 14 * .9) ** .5, -9 / (1 + 14 * .9) ** .5], [3.7, -2.4], .051)
print("Tous les nombres du chapitre 1 d'ECO7 et de ses corrigés sont confirmés.")
