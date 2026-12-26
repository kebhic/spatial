"""Recalcule les nombres du chapitre 2 d'ECO3 et de ses corrigés.   python volumes/ECO3/code/02-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("02.py")))
R4, x4, y4, mco, EFF, COMP, BORD, MOR, ZM, CON, SDEM, FAUX, CHOIX, CO, nom, X, W, y, pc, V, S, T5, P, k = (g[q] for q in "R4 x4 y4 mco EFF COMP BORD MOR ZM CON SDEM FAUX CHOIX CO nom X W y pc V S T5 P PROF".split())
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(R4 @ x4, [2, 2.5, 2.5, 4]); egal(y4, [13, 16.5, 20.5, 23]); saut = lambda j: 2 * np.eye(4)[j] + 3 * R4[:, j]; egal(saut(1), [3, 2, 1.5, 0]); egal(saut(0), [2, 1.5, 0, 0]); egal(3 * R4.sum(0), [1.5, 4.5, 4.5, 1.5])
a, u = EFF["analphabétisme"], EFF["urbanisation"]; egal(a, [-.69, .20, -.68, .34, -1.38, .26]); egal(u, [-.08, .06, -.37, .10, -.44, .11]); egal(np.corrcoef(X[:, 2], W @ X[:, 2])[0, 1], .47); egal(V[2, 4] / S[2] / S[4], -.65); egal(math.sqrt(.2 ** 2 + .34 ** 2 - 2 * .65 * .2 * .34), .26); egal([a[4] - T5 * a[5], a[4] + T5 * a[5]], [-1.90, -.86]); egal([pc(a[4]), pc(-.86), pc(-1.90)], [12.9, 8.2, 17.3], .051)
# L'astuce : même total, même écart-type
Z = np.column_stack([X, W @ X[:, 1], W @ X[:, 2] - X[:, 2]]); b, V_, _, _ = mco(Z, y); egal([b[2], math.sqrt(V_[2, 2])], a[4:], 1e-9); egal(CO.mean(), 1, 1e-9); assert nom[CO.argmax()] == "Sidi Bel Abbes" and nom[CO.argmin()] == "Illizi"; egal([CO.max(), CO.min()], [1.71, .42]); egal(CO.max() / CO.min(), 4, .15)
egal([*MOR, ZM], [.18, .017, 2.45]); egal(CON, [.17, .31, .25]); egal(SDEM[1:], [-.66, -.77, -1.44, .28])
pr = [q for n, q in COMP.items() if "^-" not in n or n.endswith("-3")]; assert len(pr) == 7 and len(COMP) == 11; egal([max(q[3] for q in pr), min(q[3] for q in pr)], [-1.17, -1.45]); egal([pc(-1.17), pc(-1.45)], [11, 13.5], .051); m = min(COMP, key=lambda n: COMP[n][0]); assert m == "route^-1"; egal([COMP[m][0], *COMP[m][3:5]], [68.6, -2.17, 1.16], .04)
for q, (s, i, si, t, st) in {3: (.304, -.71, .46, -1.42, .30), 2: (.205, -.94, .64, -1.68, .47), 1: (.085, -1.12, 1.18, -1.94, 1.05), .5: (.036, -1.38, 2.39, -2.24, 2.30), .1: (.011, -3.89, 12.58, -4.81, 12.73)}.items(): egal([BORD[q][z] for z in (1, 3, 4, 5, 6)], [s, i, si, t, st])
assert int(np.argmin(k)) == 0 and P[0] < .11; egal(FAUX[:2], [5, 18], .06); egal([FAUX[2], COMP["frontière"][5], COMP[m][5], FAUX[3]], [5, 7.19, 9.97, .002]); egal(CHOIX[:3], [62, 95.1, 87.2], .5)
# Précision de l'effet indirect, vérifiée par simulation
h = np.random.default_rng(2); x = X[:, 2]; w = W @ x; Q = np.column_stack([np.ones(48), x, w]); th = (np.linalg.inv(Q.T @ Q) @ Q.T @ h.normal(size=(48, 200000)))[2]; egal(th.std(), 1 / math.sqrt(((w - w.mean()) ** 2).sum() * (1 - np.corrcoef(x, w)[0, 1] ** 2)), .005)
# Corrigés
egal(saut(2), [0, 1.5, 2, 3]); s = math.sqrt(.06 ** 2 + .1 ** 2 - 2 * .22 * .06 * .1); egal([s, -.44 - 2.02 * .105, -.44 + 2.02 * .105], [.105, -.65, -.23]); egal([pc(-.44), pc(-.23), pc(-.65)], [4.3, 2.3, 6.3], .051)                  # 1, 3
w5 = (10 - x4) / 3; egal(w5, [3, 2.67, 2, 2.33]); egal(5 + 2 * x4 + 3 * w5, 15 + x4); egal([1 - 0 / 3, 3 - 6 / 3], [1, 1]); egal([1 - .95 ** 11, math.log(.82) / math.log(.95)], [.43, 3.9], .04); egal(COMP["distance^-3"][5], 4.57); t = {n: abs(q[3] / q[4]) for n, q in COMP.items()}; assert t["frontière"] > T5 and t["distance^-3"] > T5 and t["route^-1"] < T5     # 5, 6
assert (np.diag(W @ W) > 0).all()                                                                                                                              # 7
print("Tous les nombres du chapitre 2 d'ECO3 et de ses corrigés sont confirmés.")
