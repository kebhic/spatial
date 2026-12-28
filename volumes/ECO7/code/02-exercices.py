"""Recalcule les nombres du chapitre 2 d'ECO7 et de ses corrigés.   python volumes/ECO7/code/02-exercices.py"""
import contextlib, io, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("02.py")))
tare, etages, mco, sar, X, Y, W, N, T, MC, SA, FE, IN, ER, MU, nom, X3, Y3, P3, GR, LD, S15 = (g[q] for q in "tare etages mco sar X Y W N T MC SA FE IN ER MU nom X3 Y3 P3 GR LD S15".split())
def egal(a, b, tol=5.1e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# Exemple à la main
egal(X3.T, [[3, 2, 4], [4, 5, 9], [8, 8, 11]]); egal(Y3.T, [[36, 34, 44], [26, 28, 42], [16, 16, 28]]); egal(X3.mean(0), [3, 6, 9]); egal(Y3.mean(0), [38, 32, 20]); egal(X3.mean(1), [5, 5, 8]); egal(Y3.mean(1), [26, 26, 38]); egal([X3.mean(), Y3.mean()], [6, 30]); egal(P3, [-1.08, 3.64, -2.66, 2]); egal(tare(X3).T, [[1, 0, -1], [-1, 0, 1], [0, 0, 0]]); egal(tare(Y3), 2 * tare(X3), 1e-9)
# Propositions 1 et 2 : indicatrices = tare, avec et sans écho
I, U = np.eye(N), np.eye(T); Dm = np.column_stack([np.kron(np.ones((T, 1)), I), np.kron(U, np.ones((N, 1)))[:, 1:]]); Z = np.column_stack([X.ravel(), Dm]); f = lambda v: np.linalg.lstsq(Z, v, rcond=None)[0]; egal(f(Y.ravel())[0], MC[3][0], 1e-8); y, v = Y.ravel(), (Y @ W.T).ravel(); u, w = y - Z @ f(y), v - Z @ f(v)
l = T * LD - N * T / 2 * np.log(u @ u - 2 * GR * (u @ w) + GR ** 2 * (w @ w)); egal(GR[l.argmax()], SA[3][0], 1e-9); egal(np.linalg.slogdet(np.kron(U, I - .4 * W))[1], T * np.linalg.slogdet(I - .4 * W)[1], 1e-8); egal(W @ np.ones(N), 1, 1e-12); assert np.abs(tare(Y) @ W.T - tare(Y @ W.T)).max() > 1e-3
# Tableaux
egal(etages(X), [29, 67, 3.9], .51); egal(etages(Y), [75, 23, 2.3], .51); egal([etages(X)[2], etages(Y)[2]], [3.9, 2.3], .051)
egal([m[0] for m in MC], [.40, .30, .55, -.08]); egal([m[1] for m in MC], [.04, .02, .10, .06]); egal([q[0] for q in SA], [.28, .68, .41, .17]); egal([q[1:3] for q in SA], [(.18, .37), (.62, .75), (.31, .50), (.05, .29)]); egal([MC[3][0] - 2.01 * MC[3][1], MC[3][0] + 2.01 * MC[3][1]], [-.20, .04]); egal(S15[0][0], -.08)
egal([q[0] for q in FE], [.63, .90, .49, -.05], .011); egal([FE[3][1], IN[1]], [13, 39], 1.1); egal(IN[2], 4, .51); egal([ER[q] for q in (.05, .1, .2)], [(.50, .46), (.49, .36), (.47, .20)], 6e-3)
egal(np.corrcoef(MU, Y.mean(0))[0, 1], .99); o = np.argsort(MU); assert {nom[i] for i in o[-4:]} == {"Tipaza", "Tindouf", "Illizi", "Bejaia"} and [nom[i] for i in o[:2]] == ["Djelfa", "Oum El Bouaghi"]
# Corrigés
x2, y2 = np.array([[1, 4], [3, 8.]]), np.array([[11, 4], [15, 10.]]); c = lambda z: z - z.mean(); egal([(c(x2) * c(y2)).sum(), (c(x2) ** 2).sum()], [-8, 26]); egal(-8 / 26, -.31); egal(tare(x2).T, [[.5, -.5], [-.5, .5]]); egal(tare(y2), tare(x2), 1e-9)
s2 = (tare(X) ** 2).mean(); egal(s2 ** .5, .151, 6e-4); egal([.151 ** 2, .15 ** 2], [.0228, .0225], 6e-5); egal(.5 * .0228 / (.0228 + .0225), .25); egal((c(X) ** 2).mean() / s2, 25, 1); egal(.5 * .570 / (.570 + .0225), .48)
h = np.random.default_rng(1); a, b = h.normal(size=(2, 2, 9)); q = lambda i, t: (tare(a, i, t) * tare(b, i, t)).sum() / (tare(a, i, t) ** 2).sum(); da, db = a[1] - a[0], b[1] - b[0]; A0, B0 = a - a.mean(0), b - b.mean(0); egal((A0 * B0).sum() / (A0 ** 2).sum(), da @ db / (da @ da), 1e-9); egal(q(1, 1), c(da) @ c(db) / (c(da) @ c(da)), 1e-9)
print("Tous les nombres du chapitre 2 d'ECO7 et de ses corrigés sont confirmés.")
