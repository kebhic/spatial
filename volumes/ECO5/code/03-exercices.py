"""Recalcule les nombres du chapitre 3 d'ECO5 et de ses corrigés.   python volumes/ECO5/code/03-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("03.py")))
MAIN, ETU, PUI, VER, GRA, BRU, PRE, FA, MES, BL, COR, CAR, SANS, TST, W, X, Y, nom, monde, NOMS, verdict, P1 = (g[q] for q in "MAIN ETU PUI VER GRA BRU PRE FA MES BL COR CAR SANS TST W X Y nom monde NOMS verdict P1".split()); t = TST["deux variables"]; N = 48
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# À la main
egal([MAIN[k] for k in NOMS] + [MAIN["part"]], [1.34, .18, 2.94, 1.78, .21]); c = 5.5 / 6.94; egal([c, -2.7111 + c * 1.1111, 5.5 * 1.44 / 6.94, 1.83 ** 2], [.79, -1.83, 1.14, 3.35]); egal([MAIN["err"] + MAIN["rlag"], MAIN["lag"] + MAIN["rerr"]], 3.11)
# Propositions : moyennes des pentes (grande simulation, petites dépendances), croix, prix, test t
u0, u1, u2 = (t(monde(300000, l, r)) for l, r in ((0, 0), (.06, 0), (0, .06))); T, D = t.T, float(np.median(u0["D"])); s0 = lambda k, u: (u[k].mean() - u0[k].mean()) / .06
egal([s0("dl", u1) / T, s0("dr", u1) / T, s0("dl", u2) / T, s0("dr", u2) / (T + D)], 1, .2); assert abs(s0("dr", u1) - s0("dl", u1)) < .1 * T
for r in ETU.values(): egal(r["err"] + r["rlag"], r["lag"] + r["rerr"], 1e-9); q = r["rlag"] / N; k = 3 if r is ETU["PME", "deux variables"] else None; egal(r["part"], r["D"] / (r["T"] + r["D"]), 1e-12)
for q, y in Y.items():
    r = ETU[q, "deux variables"]; Z = np.column_stack([X, W @ (y - t.M(y))]); b, sc = np.linalg.lstsq(Z, y, rcond=None)[:2]; V = np.linalg.inv(Z.T @ Z) * sc[0] / (N - 4); egal(b[3] / math.sqrt(V[3, 3]), r["t"], 1e-6); R2 = r["rlag"] / N; egal(r["t"] ** 2, 44 * R2 / (1 - R2), 1e-9)
# Tableaux
V = {("PME", 0): [.03, 6.05, 1.51, 7.54, .25], ("PME", 1): [1.88, .48, 1.46, .06, .11], ("industrie", 0): [5.65, .50, 10.91, 5.76, .30], ("industrie", 1): [3.52, .75, 4.98, 2.21, .09], ("eau", 0): [5.09, .47, 5.88, 1.26, .03], ("eau", 1): [3.06, 2.75, 4.15, 3.85, .03]}
for (q, m), w in V.items(): r = ETU[q, ("deux variables", "et leurs voisines")[m]]; egal([r[k] for k in ("err", "rerr", "lag", "rlag", "part")], w)
O = (0, 2, 1, 3); M7 = {"rien": [4, 5, 5, 6], "erreurs 0,5": [54, 20, 49, 9], "erreurs 0,8": [96, 40, 94, 15], "influence 0,5": [52, 7, 77, 49], "influence 0,8": [95, 5, 100, 89], "effet direct des voisines": [3, 69, 33, 85], "variable oubliée, en taches": [39, 12, 38, 9]}
for k, w in M7.items(): egal([PUI[k][i] for i in O], w, .51)
R = {"rien": [93, 2, 3, 2], "erreurs 0,5": [40, 22, 9, 30], "influence 0,5": [21, 3, 51, 25], "effet direct des voisines": [65, 2, 33, 0], "variable oubliée, en taches": [55, 12, 8, 25]}
for k, w in R.items(): egal(VER[k], w, .51)
q = VER["erreurs 0,5"]; egal(100 * q[2] / (q[1] + q[2]), 29, 1); egal([GRA["erreurs 0,5"][5], BRU["err", 480][-1][1], BRU["lag", 48][-1][1], BRU["lag", 480][-1][1]], [99, 93, 15, 10], .6); assert max(v[1] for v in BRU["err", 48]) < 7.6 and max(v[1] for v in BRU["lag", 48]) < 15.6 and max(v[1] for v in BRU["lag", 480]) < 10.6
egal([v for q in Y for v in PRE[q]], [.25, 73, 41, .30, 77, 48, .03, 59, 18], .51); egal([v for q in FA.values() for v in (q[2], q[3], q[5])], [5.2, 5.6, 3.6, 13.9, 16.1, 2.7, 15.3, 16.7, 3.3], .06); egal(MES, 39, .51); egal([BL[q][1] for q in Y], [.050, .056, .381], 6e-4); egal([BL[q][0] for q in Y], [2.86, 2.45, 1.09])
egal(COR, .35); egal(48 * COR ** 2, 5.76); egal(SANS["Bechar"], 2.96); assert [k for k, v in SANS.items() if v < 3.841] == ["Bechar"]; m, e = CAR; w = nom.index; assert m[w("Bechar")] < -1 and e[w("Bechar")] < -1 and m[w("Boumerdes")] > 1 and e[w("Boumerdes")] > 1 and min(m[w("Tindouf")], m[w("Tamanrasset")]) > 1 and max(m[w(k)] for k in ("Tiaret", "Ghardaia", "Laghouat")) < -1
assert [int(verdict(ETU[q, "deux variables"])) for q in Y] == [0, 2, 3]
# Corrigés
egal([64 / 31, 10 - 50 / 81 * 18, 50 * 31 / 81, 1.1111 ** 2 / 19.136, 31 / 81], [2.06, -1.11, 19.14, .06, .38]); egal([9 + 6.5 - 15, 8 + 4.5 - 12, 7 + 1 - .5, .5 + 7 - 1.5], [.5, .5, 7.5, 6], 1e-9); D = ETU["eau", "deux variables"]["D"], ETU["PME", "deux variables"]["D"]; egal(D, [.7, 7.0], .06); egal([.7 / 21.6, math.sqrt(20.9 / .7), math.sqrt(20.9 / 7)], [.03, 5.5, 1.7], .04)
egal([400 + 525, 900 + 25], 925, 1e-9); egal([2.45 ** 2, 6 / 50, 48 * .12], [6.0, .12, 5.76]); egal([.75 * 7.54, 1 - ETU["PME", "deux variables"]["part"]], [5.7, .75], .05)
print("Tous les nombres du chapitre 3 d'ECO5 et de ses corrigés sont confirmés.")
