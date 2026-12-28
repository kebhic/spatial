"""Recalcule les nombres du chapitre 1 d'ECO6 et de ses corrigés.   python volumes/ECO6/code/01-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("01.py")))
W3, S3, P3, EST, CAS, CORR, LEC, vrai, bat, W, X, Y, nom, trois, part, urb, ana, estime = (g[q] for q in "W3 S3 P3 EST CAS CORR LEC vrai bat W X Y nom trois part urb ana estime".split()); I = np.eye(48); h = np.random.default_rng(61)
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# À la main
egal(S3, [[3.5, 2, .5], [1, 4, 1], [.5, 2, 3.5]], 1e-9); egal([np.trace(S3) / 3, S3.sum() / 3, P3], [3.67, 6, 2])
# Propositions : dérivée numérique de la forme réduite ; facteur commun ; théta = -beta ; pente de la régression
r, b, t = .4, 1.3, -.6; V = np.linalg.inv(I - r * W); S = V @ (b * I + t * W); f = lambda x: V @ (2 + b * x + t * (W @ x)); x = h.normal(size=48); d = np.zeros(48); d[7] = 1; egal(f(x + d) - f(x), S[:, 7], 1e-9); egal(V @ (b * I - r * b * W), b * I, 1e-9); assert np.abs(W @ (I - W)).max() > .01 and abs(np.trace(W)) < 1e-12
P = b * (I - W); assert np.abs(np.linalg.inv(I - r * W) @ P - P).max() > .01
V5 = np.linalg.inv(I - .5 * W); z = ana - ana.mean(); s = sum(.5 ** k * (z @ np.linalg.matrix_power(W, k) @ z) / (z @ z) for k in range(60)); egal(s, part(ana, V5), 1e-9); e = h.normal(size=(48, 20000)); y = V5 @ (1 + 2 * ana[:, None] / 10 + e); egal((z / 10 @ y / (z @ z / 100)).mean(), 2 * s, .02)
# Tableaux
T = {("industrie", "régression"): (-.89, 0, 0, -.89, 0, -.89), ("industrie", "SLX"): (-.69, -.68, 0, -.69, -.68, -1.38), ("industrie", "SAR"): (-.63, 0, .52, -.68, -.64, -1.32), ("industrie", "SEM"): (-.60, 0, .53, -.60, 0, -.60), ("industrie", "SDM"): (-.60, -.43, .34, -.65, -.92, -1.57)}
for q, w in T.items(): e = EST[q]; egal([e["b"][1], e["t"][1], e["r"], *trois(e["S"][1])], w)
for m, w in {"régression": (.04, .04, 0, .04), "SLX": (.15, .15, -.33, -.18), "SDM": (.15, .12, -.46, -.34)}.items(): e = EST["eau", m]; egal([e["b"][1], *trois(e["S"][1])], w)
e = EST["industrie", "SAR"]; pc = lambda v: 100 * (math.exp(v) - 1); c = CAS["SAR", "Setif"]; k = nom.index("Setif"); egal([pc(-.5 * e["b"][1]), pc(c[k])] + [pc(c[nom.index(q)]) for q in ("Jijel", "Bordj Bou Arreridj", "Bejaia", "Mila")] + [pc(-.5 * trois(e["S"][1])[2])], [37, 40, 6, 6, 5, 4, 94], .51); egal([c.sum() - c[k], c[k]], [.38, .34])
o = np.argsort(-c)[1:5]; assert {nom[q] for q in o} == {"Jijel", "Bordj Bou Arreridj", "Bejaia", "Mila"}
egal([e["b"][1], trois(e["S"][1])[0], bat[1], EST["industrie", "régression"]["b"][1], trois(e["S"][1])[2]], [-.63, -.68, -.82, -.89, -1.32]); egal(.89 / .63, 1.4, .02)
q = CORR[.5]; egal([q["direct"], q["urb"], q["ana"], q["lisse"], q["total"], part(ana, W), part(urb, W)], [1.07, 1.10, 1.24, 1.93, 2, .26, .05])
egal([vrai["direct"], vrai["total"]], [-.67, -1.26]); egal([v for b in LEC.values() for v in (b.mean(), b.std())], [-.80, .18, -.65, .15, -.68, .15, -1.18, .36])
# Corrigés
A = np.eye(3) - .5 * W3; egal(6 * np.linalg.inv(A)[:, 1], [4, 8, 4], 1e-9); egal(6 * np.linalg.inv(A).sum(1), 12, 1e-9); egal(np.diag(6 * np.linalg.inv(A)), [7, 8, 7], 1e-9)
egal([pc(-.132), pc(.315), pc(.34), pc(.66)], [-12.4, 37, 40.5, 93.5], .06); egal(np.linalg.inv(I - .4 * W) @ (2 * I - .8 * W), 2 * I, 1e-9)
z = np.array([-1, 2, -1.]); u = [z @ np.linalg.matrix_power(W3, k) @ z / 6 for k in (1, 2, 3)]; egal(u, [-1, 1, -1], 1e-9); egal(3 / 1.5, 2); egal([.4 / .4, .45 + .5, .05 / .5], [1, .95, .10], 1e-9)
print("Tous les nombres du chapitre 1 d'ECO6 et de ses corrigés sont confirmés.")
