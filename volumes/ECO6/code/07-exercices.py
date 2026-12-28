"""Recalcule les nombres du chapitre 7 d'ECO6 et de ses corrigés.   python volumes/ECO6/code/07-exercices.py"""
import contextlib, io, runpy
from math import log
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("07.py")))
film, annees, PERM, TEMP, SF, VIT, PER, PME, W, nom, COR, mb, C, inv, W3, S0, B3 = (g[q] for q in "film annees PERM TEMP SF VIT PER PME W nom COR mb C inv W3 S0 B3".split())
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
for k, v in {0: (3, 0, 0, 3, 0, 0), 1: (4.5, .38, 0, 1.5, .38, 0), 2: (5.34, .75, .09, .84, .38, .09), 3: (5.86, 1.05, .23, .52, .30, .14), 10: (6.87, 1.87, .88, .04, .04, .04)}.items(): egal([*PERM[k][:, 0], *TEMP[k][:, 0]], v, .0061)
egal(SF[:, 0], [7, 2, 1], 1e-9); egal(sum(annees(S0, B3, 300, False)), SF, 1e-9)
# Propositions, avec un écho dans l'année
t, r, e, b = .5, .15, .2, 1.4; a, B, F = film(W, t, r, e, b); q = annees(a, B, 400); egal(q[-1], F, 1e-9); egal(F, inv(np.eye(48) - (r + e) / (1 - t) * W) * b / (1 - t), 1e-9); v = (t + e) / (1 - r)
for k in (1, 4, 9): egal(1 - q[k - 1].sum(1) / F.sum(1), v ** k, 1e-9)
egal(sum(annees(a, B, 400, False)), F, 1e-9); egal([log(.5) / log(.5), log(.5) / log(.9)], [1, 6.6], .03)
# Tableaux
for t, v in {.3: (33, 1.7, 7), .6: (19, 3.3, 14), .9: (5, 14.2, 61)}.items(): g_, m, n95, F, q = VIT[t]; egal([100 * (1 - g_), n95], [v[0], v[2]], .51); egal(m, v[1], .051); egal(F, inv(np.eye(48) - .524 * W), 1e-9)
for n, v in {"2003-2022": (.90, -.04, .04, .96, 10, 8, 15), "2003-2012": (.91, -.17, .18, .86, 12, 6, 80), "2012-2022": (.79, .01, .05, 1.01, 7, 4, 13)}.items(): M, a, c = PER[n]; egal([M.b[0], M.r, M.b[1], 1 / (1 - M.r)], v[:4]); egal([1 / (1 - M.som), 1 / (1 - a), 1 / (1 - c)], v[4:], .51)
M, a, c = PER["2003-2022"]; egal([M.som, a, c], [.90, .87, .93]); j = nom.index("Setif"); egal([log(.5) / log(PME["g"]), log(.05) / log(PME["g"])], [6.9, 30], .2); egal([PME["F"][j, j], PME["F"][C[j] > 0, j].mean()], [10.4, -.07], .051); egal((M.r + M.b[1]) / (1 - M.b[0]), -.03); egal(PME["g"], .905, 6e-4)
egal([M.b[0], M.r, M.b[1]], [.904, -.040, .037], 6e-4); egal(mb, [.867, -.084, .102], 6e-4); egal(COR, [.95, .01, -.03]); egal(1 / (1 - COR.sum()), 12, .51); assert PER["2003-2012"][0].T == 9 and M.T == 19
# Le maximum de vraisemblance, contre un calcul direct avec des indicatrices
y, x = g["L"][1:], g["L"][:-1]; T = len(y); D_ = np.column_stack([np.kron(np.ones((T, 1)), np.eye(48)), np.kron(np.eye(T), np.ones((48, 1)))[:, 1:], x.ravel(), (x @ W.T).ravel()]); u = (y - M.r * y @ W.T).ravel(); egal(np.linalg.lstsq(D_, u, rcond=None)[0][-2:], M.b, 1e-8)
# Corrigés
egal([2 / .2, log(.5) / log(.8), 2 * .8 ** 3], [10, 3.1, 1.02], .011); egal([.75 + .25 * .375, .5 * .375 + .25 * .75, .25 * .375], [.84, .375, .094]); egal([2 / .9, 2 / .2, .2 / .4, 2 / .4, .7 / .9], [2.22, 10, .5, 5, .78]); egal(log(.5) / log(.7 / .9), 2.8, .051)
egal([1 / .04, 1 / .1, 100 * (1 - .96 ** 10), 25 * (1 - .96 ** 10)], [25, 10, 34, 8.4], .51); egal(100 * .905 ** 5, 61, .51); l = np.linalg.eigvals(W).real; egal(np.sort(np.linalg.eigvals(.6 * np.eye(48) + .3 * W).real), np.sort(.6 + .3 * l), 1e-8)
print("Tous les nombres du chapitre 7 d'ECO6 et de ses corrigés sont confirmés.")
