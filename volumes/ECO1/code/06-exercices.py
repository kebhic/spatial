"""Recalcule les nombres du chapitre 6 et de ses corrigés.   python volumes/ECO1/code/06-exercices.py"""
import contextlib, io, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): s = runpy.run_path(str(Path(__file__).with_name("06.py")))
HIST, RES, FAUX, FUT, ROB, SIM, DON, effet, GR, RO, W, g, ecart, code = (s[q] for q in "HIST RES FAUX FUT ROB SIM DON effet GR RO W g ecart code".split())
def egal(a, b, tol=6e-4): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal([v[0] for v in HIST.values()], [[10, 4, 4]] * 3); egal([v[1] for v in HIST.values()], [[8, 4, 2], [6, 6, 0], [7.2, 4.8, 1.2]])
# Propositions
c = lambda r, b, t: (r * b + t) / (1 - r); egal([c(.5, 6, 3), c(0, 6, 12), c(.25, 6, 7.5)], 12); egal(6 + 12, (6 + 3) / .5); egal(GR @ GR, GR); assert np.linalg.matrix_rank(np.column_stack([M.ravel() for M in (np.eye(48), W, W @ W)])) == 3
h = np.random.default_rng(1); y = np.zeros((2, 400000)); e = h.normal(size=y.shape)
for t in range(1, y.shape[1]): y[0, t] = .4 * y[1, t - 1] + e[0, t]; y[1, t] = .4 * y[0, t - 1] + e[1, t]
A, B = y; egal([A[1:] @ B[:-1] / (B[:-1] @ B[:-1]), A[:-1] @ B[1:] / (B[1:] @ B[1:])], .4, 8e-3); egal(A @ B / (B @ B), 0, 8e-3); egal(B.var(), 1.19, .01)
# Application
R = np.array(list(RES.values())); egal(R[:, 0], [.59, .33, .18], 6e-3); egal(R[0, 1], .05, 5e-3); egal(R[:, 2], [.47, -.03, -.02], 6e-3); egal(R[:, 3], [.010, .001, .017], 6e-4)
f = FUT["effets d'année et de wilaya"]; egal(f[:2], [.15, .15], 5e-3); egal(f[2:], .09, .01); egal(ecart.sum(), 11); egal(100 * (1 - np.exp(g[2010 - 2004, code.index("20")] / 100)), 23, .5); r = ROB["sans les cases extrêmes"]; egal(r[:2], [.10, .08], 5e-3)
egal(DON, [.18, .02, .15, .18], 5e-3); egal(SIM["influence (0,2)"], [(.18, -.05, .16, .19), (.08, .11, .08, .08)], .008); egal(SIM["choc régional durable"], [(.30, .76, .30, -.01), (.10, .07, .10, .08)], .008); egal(SIM["choc régional durable, mal mesuré"], [(.13, .10, .13, .12), (.10, .12, .10, .09)], .008)
for k in ("influence (0,2)", "choc régional durable, mal mesuré"): m, d = SIM[k]; assert (abs(DON - m) < d).all()
# Corrigés
egal(c(.8, 6, -2.4), 12); egal(c(2 / 3, 6, 0), 12); egal(effet(GR, 6, -2.4, .8), [10, 4, 4])                       # 1
egal(effet(RO, 6, 6, .5), [9, 6, 3])                                                                              # 4
egal([1 / .84, .4 / .84], [1.19, .476], 1e-3)                                                                      # 5
n = 7; J = np.ones((n, n)); G = (J - np.eye(n)) / (n - 1); egal(G @ G, (n - 2) / (n - 1) * G + np.eye(n) / (n - 1), 1e-12)   # 6
print("Tous les nombres du chapitre 6 et de ses corrigés sont confirmés.")
