"""Recalcule les nombres du chapitre 7 d'ECO4 et de ses corrigés.   python volumes/ECO4/code/07-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("07.py")))
Z, W, X, ETU, S48, VIL, REF, QUA, HAC, SLX, COU, GR, VOL, XL, L3, T, echos = (g[q] for q in "Z W X ETU S48 VIL REF QUA HAC SLX COU GR VOL XL L3 T echos".split()); h = np.random.default_rng(14)
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# Exemples à la main
a = echos(L3, .5); egal(a, [1 / 3, 2 / 3, 1 / 3], 1e-9); q = a - a.mean(); egal(q * [1, 4, 1], [-.11, .89, -.11]); egal([np.sum(q * [1, 4, 1]), np.sum(q * [4, 1, 4])], [2 / 3, -2 / 3], 1e-9); egal(QUA, [1.15, 1, 1.41]); egal(math.sqrt(4 + 4) / 2, QUA[2], 1e-9)
# Propositions : lien avec l'écho, diagonale nulle, variance et corrélation pour une loi asymétrique, somme nulle
s2 = np.exp(h.normal(size=48)); A = W @ np.linalg.inv(np.eye(48) - .5 * W); d = np.diag(A); egal(s2 @ (d - d.mean()), 48 * np.mean((s2 - s2.mean()) * (d - d.mean())), 1e-9); E = np.sqrt(s2)[:, None] * (h.exponential(size=(48, 400000)) - 1)
for B in Z.B0: egal(np.diag(B), 0, 1e-9); egal(np.trace(B), 0, 1e-9)
B = Z.B0[1]; q = np.einsum("ij,ij->j", E, B @ E); assert abs(q.mean()) < 4 * q.std() / math.sqrt(400000); egal(q.var() / (2 * s2 @ (B * B) @ s2), 1, .05); assert abs(np.corrcoef(q, Z.K[:, 0] @ E)[0, 1]) < .01
assert GR["max"] < 1845.5 and GR["max"] > 1844.5; egal([GR[p] for p in (300, 1500, 3000, 10000)], [.16, .11, .077, .042], 6e-3); egal(GR[3000] * math.sqrt(.3), GR[10000], 1e-9); y = g["Y"]["PME"]; L = np.linalg.pinv(XL); assert abs(np.sum(L[4] * (y - XL @ (L @ y)))) < 1e-12
# Tableaux
egal([ETU[q]["p"] for q in ETU], [.011, .93, .002]); egal([ETU[q]["rap"] for q in ETU], [3, 1.4, 1.5], .06); egal([ETU[q]["ce"] for q in ETU], [.19, .19, -.11]); egal([v for q in ETU for v in (*ETU[q]["ml"], *ETU[q]["gmm"], *ETU[q]["rob"])], [.25, .17, .51, .22, .38, .22, .52, .14, .75, .15, .69, .16, .41, .17, .58, .16, .53, .15])
egal(ETU["PME"]["J"], 7.9, .06); egal([*REF["égales"], *REF["selon la population"]], [1.4, 10.7, 3.7, 11.9], .06)
for q, z in (("PME", [-.54, .16, .18, .16, .19]), ("industrie", [-.68, .27, .31, .31, .28]), ("eau", [-.33, .26, .28, .23, .29])): b, m = SLX[q]; egal([b[4], m["ordinaire"][4], m["White"][4], m["Conley 300 km"][4], COU[q, "vrai"][1]], z)
egal([SLX[q][0][4] / COU[q, "vrai"][1] for q in ETU], [-2.8, -2.4, -1.1], .08)
for q, z in (("mêmes variances", [.5, 94, .5, 94, .5, 94]), ("villages 4 fois plus agités", [.45, 62, .42, 85, .5, 95]), ("villes 4 fois plus agitées", [.52, 99, .52, 72, .5, 96])): v = VIL[.3, q]; egal([v["ml"][0], v["gmm"][0], v["rob"][0]], z[::2]); egal([v["ml"][2], v["gmm"][2], v["rob"][2]], z[1::2], .51)
egal(VIL["e"], [.35, .08]); egal(VIL[1, "villages 4 fois plus agités"]["ml"][0], .48)
for q, z in (("égales", [.44, 89, .55, 87]), ("petites wilayas agitées", [.45, 85, .55, 85]), ("fort écho agité", [.47, 90, .55, 86]), ("fort écho calme", [.40, 83, .56, 88])): v = S48[q]; egal([v["ml"][0], v["rob"][0]], z[::2]); egal([v["ml"][2], v["rob"][2]], z[1::2], .51)
egal([S48["fort écho agité"]["cor"], S48["fort écho calme"]["cor"]], [.8, -.8], .02)
for n, z in ((49, [92, 91, 89, 84]), (400, [90, 90, 92, 92, 89, 82]), (2500, [89, 88, 91, 92, 92, 91])): egal(list(HAC[n].values()), z, .51)
# Corrigés 1, 3, 4, 6
V = np.array([[0, 1, 1, 1], [3, 0, 0, 0], [3, 0, 0, 0], [3, 0, 0, 0]]) / 3; a = echos(V, .5); egal(a, [2 / 3, 2 / 9, 2 / 9, 2 / 9], 1e-9); q = a - a.mean(); egal([a.mean(), q.sum(), q @ [4, 1, 1, 1], q @ [1, 4, 4, 4]], [1 / 3, 0, 1, -1], 1e-9)
egal([math.sqrt(54) / 6, math.sqrt(162) / 6, math.sqrt(18) / 2], [1.22, 2.12, 2.12]); egal([-.35 / v for v in (.20, .22, .21, .19, .12)], [-1.75, -1.59, -1.67, -1.84, -2.92])
P = np.diag(L3 @ L3); egal(P, [.5, 1, .5], 1e-9); egal((P - 2 / 3) @ [1, 4, 1], 1, 1e-9)
print("Tous les nombres du chapitre 7 d'ECO4 et de ses corrigés sont confirmés.")
