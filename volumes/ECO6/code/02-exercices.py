"""Recalcule les nombres du chapitre 2 d'ECO6 et de ses corrigés.   python volumes/ECO6/code/02-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("02.py")))
V3, V, W, C, s, r, bas, haut, col, nom, T, P2, GRI, F, fin, th, ordre = (g[q] for q in "V3 V W C s r bas haut col nom T P2 GRI F fin th ordre".split()); I = np.eye(48); inv = np.linalg.inv; k = nom.index
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(6 * V3, [[7, 4, 1], [2, 8, 2], [1, 4, 7]], 1e-9); egal(6 * V3.sum(0), [10, 16, 10], 1e-9)
# Propositions
egal(sum(r ** q * np.linalg.matrix_power(W, q) for q in range(80)), V, 1e-9); egal(V.sum(1), 1 / (1 - r), 1e-9); assert np.abs(fin - th).max() < .005
for j in (3, 20): A = r * W.copy(); A[j] = 0; b = A[:, j].copy(); f = np.linalg.solve(I - A + np.outer(A[:, j], I[j]), b); f[j] = 1; egal(f, F[:, j], 1e-9)                                     # chance d'atteindre j : système direct
assert (V.argmax(0) == np.arange(48)).all(); egal(s[:, None] * V, (s[:, None] * V).T, 1e-9)
for m in (0, 3): egal(1 - (1 - r) * sum(r ** q for q in range(m + 1)), r ** (m + 1), 1e-9)
# Tableaux
egal([r, bas, haut], [.52, .23, .77]); assert (V > 0).all() and round(100 * np.mean(W == 0)) == 90 and ordre.max() == 9; i, j = np.unravel_index(V.argmin(), V.shape); assert (nom[i], nom[j]) == ("Annaba", "Ain Temouchent"); egal(V.min() * 1e7, 5.4, .06)
for n, a, b in (("El Bayadh", 2.83, 8), ("Sidi Bel Abbes", 2.76, 7), ("Bouira", 2.60, 7), ("Illizi", 1.48, 2), ("Tindouf", 1.52, 2), ("Tizi Ouzou", 1.68, 3)): egal(col[k(n)], a); assert s[k(n)] == b
o = np.argsort(-col); assert [nom[q] for q in o[:3]] == ["El Bayadh", "Sidi Bel Abbes", "Bouira"] and {nom[q] for q in o[-3:]} == {"Illizi", "Tindouf", "Tizi Ouzou"}; egal(np.corrcoef(col, s)[0, 1], .94); egal([V[k("Illizi"), k("Ouargla")], V[k("Ouargla"), k("Illizi")]], [.34, .11]); assert s[k("Ouargla")] == 6
for q, a, b in ((r, (48, 25, 13, 7, 4), (51, 35, 11, 2, 0)), (.8, (20, 16, 13, 10, 8), (26, 36, 23, 10, 4))): egal(100 * np.array(T[q][0][:5]), a, .51); egal(100 * np.array(T[q][1][:5]), b, .51)
egal(100 * sum(T[r][1][:3]), 97, .6)
for q, a, b in ((bas, 1.30, 1.01), (r, 2.10, 1.08), (haut, 4.44, 1.26)): egal([1 / (1 - q), np.trace(inv(I - q * W)) / 48], [a, b])
egal(P2[1.5], [[-.8, -1.2], [-1.2, -.8]], 1e-9); egal(P2[-.5][0], [1.33, -.67]); egal([sum(2.25 ** q for q in range(m + 1)) for m in (1, 2, 3, 4)], [3.25, 8.31, 19.70, 45.33]); egal(8 * 200 ** 4 / 1e9, 12.8, 1e-9); egal(GRI.sum(), 2.10)
# Corrigés
A = inv(np.array([[1, -.6], [-.6, 1]])); egal(A[0], [1.5625, .9375], 1e-9); egal(.4 * A[0], [.625, .375], 1e-9); egal([.6 ** 5, .6 ** 6, .9 ** 28, .9 ** 29], [.078, .047, .052, .047], 6e-4); egal([4 / 8, 2 / 7, 1 / 7], [.5, .29, .14])
L = inv(np.eye(2) - np.array([[.2, .3], [.4, .1]])); egal(L, [[1.5, .5], [.67, 1.33]]); egal(L.sum(0), [2.17, 1.83]); egal(L.sum(1), [2, 2], 1e-9)
egal(col, s * (V / s).sum(1), 1e-9); assert (s / s.max() <= (1 - r) * col + 1e-12).all() and ((1 - r) * col <= s / s.min() + 1e-12).all(); egal(col.mean(), 1 / (1 - r), 1e-9); egal(1 / 5.5, .18)
print("Tous les nombres du chapitre 2 d'ECO6 et de ses corrigés sont confirmés.")
