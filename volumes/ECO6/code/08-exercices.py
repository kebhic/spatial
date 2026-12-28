"""Recalcule les nombres du chapitre 8 d'ECO6 et de ses corrigés.   python volumes/ECO6/code/08-exercices.py"""
import contextlib, io, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("08.py")))
quantiles, egales, naturelles, loupe, A6, B6, CAR, LOU, DEC, H, T, sur, pp, ee, o_, PR, pt, JOB, TOT, CLA, nom, C, V, be = (g[q] for q in "quantiles egales naturelles loupe A6 B6 CAR LOU DEC H T sur pp ee o PR pt JOB TOT CLA nom C V be".split()); k = nom.index
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
assert (quantiles(A6, 3) == [0, 0, 1, 1, 2, 2]).all() and (quantiles(B6, 3) == quantiles(A6, 3)).all() and (egales(A6, 3, 0) == 2).all(); egal([loupe(A6, quantiles(A6, 3), 3), loupe(B6, quantiles(B6, 3), 3), 100 * 5 / 105], [21, 1.05, 4.8], .051)
# Propositions
v = CAR["Envoie (indirect)"]
for f in (np.log, np.sqrt, lambda z: 7 * z ** 3 + 1): assert (quantiles(f(v)) == quantiles(v)).all()
d = np.diag(V); assert (quantiles(.001 * d) == quantiles(d)).all() and (quantiles(1000 * d) == quantiles(d)).all(); assert np.corrcoef(quantiles(-d), quantiles(d))[0, 1] < -.98; egal(loupe(v, quantiles(v)), v.max() / (v.max() - v.min()), 1e-9)
# Tableaux
for n, w in {"Garde (direct)": (6.6, 7.0, 5, 19), "Reçoit (indirect)": (6.3, 6.6, 5, 18), "Envoie (indirect)": (2.6, 11.0, 76, 1.3), "Reçoit de Djelfa": (0, 6.7, 100, 1)}.items(): a, b, L = LOU[n]; egal([a, b], w[:2], .051); egal(100 * (1 - a / b), w[2], .51); egal(L["quantiles"], w[3], .51 if w[3] > 5 else .051)
q = CAR["Garde (direct)"]; assert nom[q.argmin()] == "Laghouat" and nom[q.argmax()] == "Guelma" and len(set(egales(q, bas=0))) == 1
for n, e, m in (("quantiles", (10, 10, 9, 10, 9), 92), ("égales", (4, 17, 13, 9, 5), 93), ("naturelles", (2, 14, 12, 14, 6), 94), ("depuis zéro", (0, 8, 18, 16, 6), 90)): assert tuple(np.bincount(DEC[n], minlength=5)) == e; egal(100 * H[n], m, .51)
assert (T == T[0]).all(0).sum() == 15 and round(100 * (DEC["quantiles"] != DEC["depuis zéro"]).mean()) == 54
S3 = np.argsort(-sur)[:3]; assert {nom[i] for i in S3} == {"Tamanrasset", "Adrar", "Illizi"}; egal([100 * sur[S3].sum(), 100 * pp[S3].sum(), 100 * ee[S3].sum()], [57, 1.8, .8], .51); i = k("Alger"); egal([100 * sur[i], 100 * pp[i]], [.03, 9], .4); egal(TOT, 13.2, .051); egal([JOB[i], JOB[k("Tindouf")]], [11400, 66], 50)
P95 = {nom[i] for i in np.flatnonzero(PR > .95)}; mil = {nom[i] for i in np.flatnonzero((PR > .5) & (PR <= .95))}; assert P95 == {"Djelfa", "Laghouat"} and mil == {nom[i] for i in np.flatnonzero(C[k("Djelfa")])} - {"Laghouat"} and len(mil) == 7; assert ((PR > .05) & (PR <= .5)).sum() == 7 and (PR <= .05).sum() == 32 and all(.05 < PR[k(n)] <= .5 for n in ("Illizi", "El Bayadh", "El Oued")); egal([pt[k("Tiaret")], PR[k("Tiaret")]], [.7, .75], .02)
for n, w in {"une seule teinte": (98, 90, 78, 63, 44), "arc-en-ciel": (32, 91, 88, 97, 53), "deux teintes": (50, 77, 98, 76, 37)}.items(): egal(CLA[n], w, .51)
# Corrigés
egal([1 - 48 / 50, 1 / .04, 1 - 10 / 50, 1 / .8, 1 / .06], [.04, 25, .8, 1.25, 16.67]); assert len(set(egales(np.array([48, 49, 50, 50, 10.]))[:4])) == 1; egal([.02 * 1e6, .02 * 2e4, 50 ** .5, 50 ** 2 / 50], [20000, 400, 7.07, 50]); egal(v.max() / 5, 2.19); assert (np.argsort(-v)[:10][:9] == np.argsort(-v)[:9]).all() and set(np.flatnonzero(DEC["quantiles"] == 4)) == set(np.argsort(-v)[:9])
for a in (.79, .81): assert (len(set(egales(np.array([a, .9, 1.]), 5, 0))) == 1) == (a >= .8)
print("Tous les nombres du chapitre 8 d'ECO6 et de ses corrigés sont confirmés.")
