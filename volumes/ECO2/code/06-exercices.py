"""Recalcule les nombres du chapitre 6 et de ses corrigés.   python volumes/ECO2/code/06-exercices.py"""
import contextlib, io, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("06.py")))
lig, ray, pui, choc, moran, maxi, C4, y4, C, D, B, y, nom = (g[k] for k in ("par_ligne", "rayon", "puissances", "choc", "moran", "maximum", "C4", "y4", "C", "D", "B", "y", "nom"))
def egal(a, b, tol=6e-4): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
un = np.ones
# Texte : quatre villes
v = un(4); S = []
for _ in range(5): v = C4 @ v; S.append(v.sum())
assert S == [8, 18, 38, 84, 180] and v.tolist() == [48, 48, 59, 25]; egal(pui(C4, 5), [2, 2.25, 2.111, 2.211, 2.143]); t = ray(C4); egal(t, 2.170)
egal(lig(C4) @ y4, [25, 20, 23.3, 30], .04); egal(C4 @ y4 / t, [23.0, 18.4, 32.3, 13.8], .05); egal(C4.sum(1) / t, [.92, .92, 1.38, .46], 5e-3)
egal(choc(lig(C4), .5, un(4)), 2); egal(choc(C4 / t, .5, un(4)), [1.98, 1.98, 2.26, 1.52], 5e-3); egal(.5 / t, .230)
# Texte : propositions, sur 200 matrices tirées au hasard
h = np.random.default_rng(6)
for _ in range(200):
    M = h.random((7, 7)) * (h.random((7, 7)) < .6); np.fill_diagonal(M, 0); s = M.sum(1); assert ray(M) <= s.max() + 1e-9
    N = M + M.T; assert N.sum() / 7 - 1e-9 <= ray(N) <= N.sum(1).max() + 1e-9; e = np.linalg.eigvalsh(N); egal(e.max(), ray(N), 1e-9); assert e.min() < 0
    if (s > 0).all(): egal(choc(lig(M), .7, un(7)), 1 / .3, 1e-9); egal(ray(lig(M)), 1, 1e-9)
K = np.zeros((48, 48))
for i, o in enumerate(np.argsort(np.where(D > 0, D, np.inf), 1)): K[i, o[:4]] = 1
egal(ray(K), 4, 1e-9)
# Texte : les 48 wilayas
tC, tB = ray(C), ray(B); egal([C.sum() / 48, tC, C.sum(1).max()], [4.875, 5.514, 8]); assert C[nom.index("Tindouf")].sum() == 2 and C[nom.index("Djelfa")].sum() == 8 and C[nom.index("Alger")].sum() == 3
for W, a, b, l in ((C, .2692, .0570, -144.608), (C / 8, .2692, .4564, -144.608), (C / tC, .2692, .3146, -144.608), (lig(C), .2648, .4903, -146.679)):
    r, L = maxi(W, y); egal([moran(W, y), r], [a, b], 6e-5); egal(L, l)
egal([.0570 * 8, .0570 * 5.514], [.456, .314])
a, b = choc(C / tC, .5, un(48)), choc(B / tB, .5, un(48))
for v, p, q in (("Tindouf", 1.32, 1.19), ("Tamanrasset", 1.67, 1.17), ("Béjaïa", 1.84, 2.06), ("Alger", 1.48, 2.45), ("Djelfa", 2.56, 1.81)): egal([a[nom.index(v)], b[nom.index(v)]], [p, q], 6e-3)
assert nom[a.argmax()] == "Djelfa" and nom[b.argmax()] == "Blida"; egal([a.min(), a.max(), b.min(), b.max()], [1.32, 2.56, 1.17, 2.48], 6e-3)
# Corrigés
L3 = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0.]]); egal(np.linalg.eigvalsh(L3), [-2 ** .5, 0, 2 ** .5], 1e-9); egal((L3 / ray(L3)).sum(1), [.707, 1.414, .707])          # 1
egal([.24 / 8, .03 * 5.514], [.03, .165])                                                                                                                        # 3
egal(pui(L3, 4), [1.333, 1.5, 1.333, 1.5]); egal(pui(L3 + np.eye(3), 3), [7/3, 17/7, 41/17]); egal([7/3, 17/7, 41/17, 1 + 2 ** .5], [2.333, 2.429, 2.412, 2.414])   # 4
G = np.zeros((25, 25))
for i in range(25):
    for a_, b_ in ((1, 0), (-1, 0), (0, 1), (0, -1)): G[i, (i // 5 + a_) % 5 * 5 + (i + b_) % 5 if a_ == 0 else (i // 5 + a_) % 5 * 5 + i % 5] = 1
assert (G.sum(1) == 4).all(); egal(ray(G), 4, 1e-9)                                                                                                             # 5
T = np.array([[0, 1, .01], [1, 0, .01], [.01, .01, 0]]); egal(ray(T), 1.0002, 1e-6); egal((T / ray(T))[2].sum(), .02, 1e-5); egal(lig(T)[2], [.5, .5, 0])         # 7
w = np.linalg.eigvalsh(C / tC); egal([w.min(), w.max()], [-.530, 1]); egal(1 / w.min(), -1.89, 6e-3)                                                             # 8
print("Tous les nombres du chapitre 6 et de ses corrigés sont confirmés.")
