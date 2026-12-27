"""Recalcule les nombres du chapitre 9 d'ECO4 et de ses corrigés.   python volumes/ECO4/code/09-exercices.py      Environ trois minutes."""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("09.py")))
TOUR, CLE, RANG, CAL, CTR, REEL, MAIN, c5, a, b = (g[q] for q in "TOUR CLE RANG CAL CTR REEL MAIN c5 a b".split()); M = g["METHODES"]
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(MAIN["A"], [-.1, .063, .118], 6e-4); egal(MAIN["B"], [0, .316, .316], 6e-4); egal([.118 ** 2, .316 ** 2], [.014, .1], 6e-4)
v = np.array([.2, .3, .3, .4]); egal([v.mean(), ((v - .4) ** 2).mean(), v.var(), .01 + v.var(), math.sqrt(.015)], [.3, .015, .005, .015, .12], 3e-3)
m = lambda p, R: 196 * math.sqrt(p * (1 - p) / R); egal([m(.95, R) for R in (100, 1000, 10000, 200, 300, 2000)] + [m(.6, 300)], [4.3, 1.4, .4, 3, 2.5, 1, 5.5], .06); egal(.95 * .05 * (1.96 / .005) ** 2 / 1000, 7.3, .05)
# Tableaux du tournoi
Q = TOUR["48", "influence"]
for k, z in zip(M, ([.63, .18, 85, 81], [.43, .11, 91, 77], [.61, .20, 93, 61], [.55, .12, 90, 86], [.55, .13, 86, 87], [.38, .15, 88, 55])): egal([Q[k]["med"], Q[k]["err"]], z[:2]); egal([Q[k]["cov"], Q[k]["oui"]], z[2:], .51)
S = ("rien", "cause cachée (SEM)", "effet direct (SLX)", "les deux (SDEM)")
for k, z in zip(M, ([14, 60, 45, 90], [9, 53, 38, 87], [5, 24, 77, 82], [9, 70, 66, 92], [12, 73, 63, 91], [11, 55, 10, 52])): egal([TOUR["48", s][k]["oui"] for s in S], z, .51)
egal([CLE["48", s] for s in S], [1, 17, 1, 44], .51); egal(CLE["48", "influence"], 38, .51); egal([CLE["400", s] for s in S], [0, 6, 2, 99], .51)
for k, z in (("vraisemblance", [6, 100, 88, 100]), ("instruments", [5, 7, 100, 99]), ("vraisemblance prudente", [6, 100, 5, 100])): egal([TOUR["400", s][k]["oui"] for s in S], z, .51)
for s in TOUR:
    if s[0] == "48" and s[1].startswith("influence"): assert min(TOUR[s], key=lambda k: TOUR[s][k]["err"]) == "vraisemblance"
assert min(TOUR["48", S[2]], key=lambda k: TOUR["48", S[2]][k]["err"]) == "vraisemblance prudente"
egal([a.mean(), b.mean()], [.137, .148], 6e-4); egal(np.corrcoef(a, b)[0, 1], .28); egal([v for R in (20, 100, 500) for v in RANG[R]], [38, 39, 22, 28, 3, 9], .51)
# Correction et deux clés
for r, z in ((0, [-.06, 92, .01, 95]), (.3, [.23, 91, .30, 95]), (.5, [.43, 91, .50, 95]), (.7, [.64, 91, .70, 95])): q = CTR[r]; egal([q[0], q[2]], z[::2]); egal([q[1], q[3]], z[1::2], .51); assert 94.5 <= q[4] <= 96.5
for q, z in (("PME", [.25, -.09, .59, .32, -.07, .66]), ("industrie", [.52, .26, .79, .59, .28, .84]), ("eau", [.41, .08, .74, .50, .11, .82])): e = c5["ETU"][q]; egal([e["ml"], e["ml"] - 1.96 * e["seml"], e["ml"] + 1.96 * e["seml"], *CAL[q][1]], z)
for q, z, o in (("PME", [1.18, .36, -.30, .22], 0), ("industrie", [1.08, .24, .34, .17], 1), ("eau", [.93, .31, .39, .17], 1)): i, p = REEL[q]["instruments"], REEL[q]["vraisemblance prudente"]; egal([*i, *p], z); assert (abs(i[0]) > 1.96 * i[1] and abs(p[0]) > 1.96 * p[1] and i[0] * p[0] > 0) == bool(o)
egal([.24 * .55, 1 / (1 - .28), 1 / (1 - .9)], [.13, 1.4, 10], .015)
print("Tous les nombres du chapitre 9 d'ECO4 et de ses corrigés sont confirmés.")
