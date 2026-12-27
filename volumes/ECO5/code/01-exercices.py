"""Recalcule les nombres du chapitre 1 d'ECO5 et de ses corrigés.   python volumes/ECO5/code/01-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("01.py")))
MAIN, ETU, ATT, FA, PUI, APR, APS, LOC, FOR, TST, W, X, L4, MORAN, nom = (g[q] for q in "MAIN ETU ATT FA PUI APR APS LOC FOR TST W X L4 MORAN nom".split()); h = np.random.default_rng(15)
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# À la main
q = MAIN["constante"]; egal(q[0], [3, 1, -2, -2], 1e-9); egal(q[1], [1, .5, -.5, -2], 1e-9); egal(q[2:], [.47, -1 / 3]); q = MAIN["constante et distance"]; egal(q[0], [.3, .1, -1.1, .7], 1e-9); egal(q[1], [.1, -.4, .4, -1.1], 1e-9); egal(q[2:], [-.68, -.70])
# Propositions : pivot, moments, pente du SEM, contributions
T = TST["+ analphabétisme"]; E = h.normal(size=(48, 300000)); I = T.I(E); egal([I.mean(), I.std()], [T.m, T.sd], 6e-4); y = X @ [3, -.1, .4] + 7 * E[:, 0]; egal(T.I(y), I[0], 1e-9); egal(TST["constante"].m, -1 / 47, 1e-12)
y = g["Y"]["industrie"]; e = T.M @ y; s2 = e @ e / 48
def ll(l): B = np.eye(48) - l * W; v = B @ e; return np.linalg.slogdet(B)[1] - v @ v / (2 * s2)
egal((ll(1e-5) - ll(-1e-5)) / 2e-5, 48 * float(T.I(y)), 1e-4); egal(LOC[1].mean(), float(T.I(y)), 1e-12)
# Tableaux
M = list(TST); Z = {"PME": [.26, .32, -.02, -.13], "industrie": [.43, .46, .23, .18], "eau": [.24, .21, .21, .17]}; P = {"PME": [.002, 0, .41, .85], "industrie": [0, 0, .004, .011], "eau": [.004, .008, .006, .016]}
for q in Z: egal([ETU[q, m]["I"] for m in M], Z[q]); egal([ETU[q, m]["p"] for m in M], P[q], 6e-3 if q == "PME" else 1.1e-3)
egal(ETU["industrie", M[3]]["pm"], .018, 2e-3); egal([ATT[j][0] for j in (0, 2, 5, 10)], [-.021, -.039, -.063, -.097], 6e-4)
egal([FA["normale"][1], FA["normale"][3]], [4.4, .6], .06); egal([v for q in FA.values() for v in (q[0], q[2])], [4.8, 5.1, 4.3, 4.7, 10.5, 15.1, 16, 18.5], .06)
egal([v[0] for v in PUI.values()], [5, 37, 73, 98, 73, 4, 61, 5, 14, 0], .51); egal([v[1] for v in PUI.values()], [-.03, .09, .20, .45, .19, -.03, .15, -.04, .04, -.18])
egal(APR[1], .059, 6e-4); egal(T.sd, .088, 6e-4); egal(APR[2], 1.9, .06); egal(APR[4:], [20, 36], .51); egal([APS[q][3] for q in APS], [.98, .83, .68]); egal(FOR[2], 0)
z, loc = LOC; o = np.argsort(-loc); egal(100 * loc[o[:10]].sum() / loc.sum(), 89, .51); w = lambda n: nom.index(n); assert all(z[w(n)] > 0 for n in ("Tipaza", "Alger", "Blida", "Tindouf")) and all(z[w(n)] < 0 for n in ("Adrar", "Ouargla", "Ghardaia")); assert {nom[i] for i in o[:5]} == {"Tipaza", "Alger", "Adrar", "Blida", "Ouargla"} and {nom[i] for i in o[-2:]} == {"Tindouf", "Constantine"}
# Corrigés 1, 3, 5, 6, 7
L5 = np.diag([1., .5, .5, .5], 1) + np.diag([.5, .5, .5, 1.], -1); e = np.array([2., 1, -3, 1, -1]); egal(L5 @ e, [1, -.5, 1, -2, 1], 1e-9); egal([e.sum(), e @ L5 @ e, e @ e, e @ L5 @ e / (e @ e)], [0, -4.5, 16, -.28])
egal([.2 / math.sqrt(.0064), .5 * math.erfc(2.5 / math.sqrt(2)), (.12 + 1 / 47) / .09, 25 / 1000], [2.5, .006, 1.6, .025], .04)
e = np.array([10., 0, 0, 0]); e -= e.mean(); egal(e, [7.5, -2.5, -2.5, -2.5], 1e-9); v = L4 @ e; egal(v, [-2.5, 2.5, -2.5, -2.5], 1e-9); egal([e @ v, e @ e, e @ v / (e @ e)], [-12.5, 75, -.17]); egal(e * v / 18.75, [-1, -.33, .33, .33])
t = np.array([-.1, .4]); k = T.M @ W @ X[:, 1:] @ t; Q = E[:, :100000] + k[:, None]; Q = T.M @ Q; a = (Q * (W @ Q)).sum(0); assert abs(a.mean() - np.trace(T.M @ W) - k @ W @ k) < 4 * a.std() / math.sqrt(1e5)
print("Tous les nombres du chapitre 1 d'ECO5 et de ses corrigés sont confirmés.")
