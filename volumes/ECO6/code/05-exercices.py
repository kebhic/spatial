"""Recalcule les nombres du chapitre 5 d'ECO6 et de ses corrigés.   python volumes/ECO6/code/05-exercices.py   (une minute)"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("05.py")))
MAIN, OMB, MOD, TAB, COUV, ETO, RG, recul, pentes, W, N, X, GR, nom, Q95 = (g[q] for q in "MAIN OMB MOD TAB COUV ETO RG recul pentes W N X GR nom Q95".split()); inv = np.linalg.inv
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(MAIN["se"], 1.70); egal(MAIN["droite"], [2.67, 9.33]); egal(MAIN["recul"], [3.31, 10.87]); egal(MAIN["tirages"], [3.31, 10.85], .03); egal([.25 - Q95 * .01, 9 - Q95 * .36], [.2116, 7.617], 6e-4)
for r, v in {0: (2.7, 3, 3.3), .5: (5, 6, 7.5), .8: (10, 15, 30)}.items(): egal(OMB[r], v, .051)
# Propositions : signe de g(rho), pentes nulles, borne infinie
t = np.eye(N)[:0]; a = pentes(GR, "SAR", 2, "indirect")[:, 2]; assert (np.sign(a) == np.sign(GR)).all(); d = 1e-6; egal([pentes(0., "SAR", 2, "indirect")[2], (pentes(d, "SAR", 2, "indirect")[2] - pentes(-d, "SAR", 2, "indirect")[2]) / 2 / d], [0, 1], 1e-5); assert recul(1, .85, .01, .01)[1] == math.inf and recul(1, .85, .01, .076 ** 2)[1] < math.inf
# Le raccourci du recul, contre une estimation contrainte faite à la main
for (q, m), e, c in ((("industrie", "SDM"), "total", -1.), (("PME", "SDM"), "direct", -.2), (("industrie", "SAR"), "indirect", -.4)):
    M = MOD[q, m]; y = g["Y"][q]; best = -1e9
    for r in np.linspace(-.9, .98, 3761) + 1e-7: p = pentes(r, m, 2, e); u = y - r * W @ y; b = M.P @ u; b = b - M.A @ p * (p @ b - c) / (p @ M.A @ p); best = max(best, np.log(1 - r * g["om"]).sum() - N / 2 * math.log(((u - M.Z @ b) ** 2).sum()))
    egal(M.LR(2, e, c)[0], 2 * (M.Lm[0] - best), .01)
# Tableaux
for e, v in {"direct": (-.68, -.97, -.39, -.98, -.39, -.98, -.37), "indirect": (-.64, -1.28, -.01, -1.95, -.22, -1.77, -.21), "total": (-1.32, -2.10, -.54, -2.77, -.73, -2.55, -.72)}.items(): t = TAB["industrie", "SAR", e]; egal([t["c"], *t["droite"]], v[:3]); egal(t["tirages"], v[3:5], .025); egal(t["recul"], v[5:])
for k, v in {("industrie", "SDM"): (-.92, -1.86, -.27, -1.57, -2.54, -.92), ("PME", "SAR"): (-.13, -.47, .06, -.54, -.93, -.29), ("PME", "SDM"): (-.48, -.77, -.21, -.81, -1.05, -.61), ("eau", "SAR"): (.03, -.22, .35, .07, -.41, .61), ("eau", "SDM"): (-.46, -1.40, .20, -.34, -1.36, .36)}.items(): i, t = TAB[*k, "indirect"], TAB[*k, "total"]; egal([i["c"], *i["recul"], t["c"], *t["recul"]], v)
for r, v in {0.: (94, 91, 93, 90, 92, 93), .3: (86, 91, 92, 88, 92, 92), .524: (83, 92, 93, 87, 92, 93), .8: (74, 91, 90, 76, 91, 90)}.items(): egal([*COUV[r]["indirect"], *COUV[r]["total"]], v, .56)
be = MOD["industrie", "SAR"].b[2, 0]
for (b, r), v in {(False, 0): (.2, .7, .6), (False, .524): (0, 4.5, 4.3), (True, 0): (6.6, 8.3, 6.5), (True, .3): (4.5, 32, 27), (True, .524): (37, 81, 77)}.items(): egal(ETO[b, r][:3], v, .56 if v[0] > 30 or v[1] > 30 else .051)
z = {e: TAB["industrie", "SAR", e] for e in ("direct", "indirect", "total")}; egal([z[e]["c"] / z[e]["se"] for e in z], [-4.54, -1.98, -3.33]); egal([z[e]["LR0"] for e in z], [15.70, 10.89, 15.70]); M = MOD["industrie", "SAR"]; egal([be / math.sqrt(M.cov()[2, 2]), math.sqrt(M.cov()[-1, -1])], [-4.32, .14])
for n, w, p, a, b in (("une wilaya, une voix", "El Bayadh", 98, .19, .88), ("selon les emplois", "Alger", 97, .76, 1.99)): i = nom.index(w); r = RG[n]; assert r["best"][0] == i; egal(100 * r["prem"][i], p, 1); egal(r["q"][[0, 2], i], [a, b], .025)
# Corrigés
egal([2 / .4, 2 / .5, 2 / .3, .1 / .4], [5, 4, 6.67, .25]); egal([-1 / 5, 1.667 / 5], [-.2, .33]); s = math.hypot(1.25, .625); egal([s, 5 - 1.96 * s, 5 + 1.96 * s], [1.40, 2.26, 7.74]); egal(recul(4, .2, 1, .01), [2.48, 8.16], 6e-3)
egal([.15 / .1, .15 / 1.96], [1.5, .077], 6e-4); egal(.8 / .45, 1.78)
print("Tous les nombres du chapitre 5 d'ECO6 et de ses corrigés sont confirmés.")
