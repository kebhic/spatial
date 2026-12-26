"""Recalcule les nombres du chapitre 10 d'ECO3 et de ses corrigés.   python volumes/ECO3/code/10-exercices.py"""
import contextlib, io, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("10.py")))
JEU, RES, PUISS, ERR, W, W2 = (g[q] for q in "JEU RES PUISS ERR W W2".split())
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(JEU[0], .5, 1e-9); egal(JEU[1], [13.33, 16.67]); egal(JEU[2], [4, 2], 1e-9)
# Propositions : l'équilibre minimise le coût de chacun ; la diffusion est un SDM
h = np.random.default_rng(1); a, c = h.normal(size=48), .8; y = np.linalg.solve(np.eye(48) - c / (1 + c) * W, a / (1 + c)); v = W @ y; cout = lambda z: .5 * (z - a) ** 2 + c / 2 * (z - v) ** 2; assert (cout(y) <= cout(y + 1e-3)).all() and (cout(y) <= cout(y - 1e-3)).all()
k, al, ph, ga = h.normal(size=48), .35, .2, .6; A = np.linalg.solve(np.eye(48) - ga * W, ph * k); y = A + al * k; egal(y, ga * W @ y + (al + ph) * k - al * ga * W @ k, 1e-12)
# Illustrations
P, I, J, E, S = (RES[n] for n in ("PME", "industrie", "ANSEJ", "eau", "eau sans population")); egal([P["w"]["SLX"], J["w"]["SAR"], J["w"]["linéaire"], E["w"]["linéaire"], E["w"]["SAR"], E["w"]["SEM"], S["w"]["linéaire"], S["w"]["SAR"], S["w"]["SEM"]], [39, 12, 37, 53, 16, 16, 9, 31, 30], .51)
for q, m in ((P, "SLX"), (J, "linéaire"), (E, "linéaire")): assert max(q["w"], key=q["w"].get) == m
b = I["R"]["SDM"]; egal([b["r"], b["b"][1], b["b"][3]], [.34, -.60, -.44]); assert b["b"][0] < 0 and b["b"][2] < 0; assert (P["R"]["SLX"]["b"] < 0).all()
egal([J["sar"], *J["rho"], S["sar"], E["sar"], S["mor"], E["mor"]], [.13, -.34, .56, .41, .04, .21, -.02]); egal([PUISS[r] for r in (.2, .4, .6)], [8, 31, 73], .51)
egal([ERR[k] for k in ("théorie juste", "AICc", "moyenne", "toujours GNS", "théorie fausse")], [[.16, .18], [.21, .24], [.22, .23], [.23, .22], [.31, .27]]); egal([ERR[k][0] for k in ("juste, avec garde-fou", "fausse, avec garde-fou")], [.17, .25])
# Corrigés 1, 3, 7
r = .75; z = np.linalg.solve(np.eye(2) - r * W2, np.array([10, 20]) / 4); egal(z, [14.29, 15.71]); egal([z[1] - z[0], z.mean()], [1.43, 15]); egal([.1 - 2 * .15, .1 + 2 * .15], [-.2, .4], 1e-9); egal([.04 / .08, .10 / .15], [.5, .67])
print("Tous les nombres du chapitre 10 d'ECO3 et de ses corrigés sont confirmés.")
