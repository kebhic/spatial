"""Recalcule les nombres du chapitre 8 d'ECO5 et de ses corrigés.   python volumes/ECO5/code/08-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("08.py")))
PETIT, SEN, COM, FAUX, VAL, GAIN, VW, SIM, GAR, LEV, W, X, Y, nom, rac, NOM, FAM, CACHE = (g[q] for q in "PETIT SEN COM FAUX VAL GAIN VW SIM GAR LEV W X Y nom rac NOM FAM CACHE".split()); N = 48; h = np.random.default_rng(85); FN = list(FAM)
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# À la main
a, b = PETIT["je cache une commune"], PETIT["je cache la paire"]; assert list(a[0]) == [3, 2, 7, 6, 8, 10] and list(b[0]) == [6, 6, 3, 10, 7, 7]; egal([a[1], b[1], a[3], b[3], a[3] / a[1], b[3] / b[1]], [1.41, 2.97, 3.32, 4.08, 2.35, 1.37], .01)
# Propositions : le souffleur, le raccourci (seul et par groupe), la fausse W
c = .6; e = h.normal(size=(2, 400000)); u = c * e[0] + math.sqrt(1 - c * c) * e[1]; egal(np.var(u - c * e[0]), 1 - c * c)
H = X @ np.linalg.pinv(X); y = Y["industrie"]; e = y - H @ y; egal(e / (1 - np.diag(H)), VAL["industrie", "elle seule"]["régression"], 1e-9)
for i in (0, 20): G = CACHE["et ses voisines"][i]; d = np.linalg.solve(np.eye(G.sum()) - H[np.ix_(G, G)], e[G]); egal(d[np.flatnonzero(G).searchsorted(i)], VAL["industrie", "et ses voisines"]["régression"][i], 1e-9)
x = X[:, 2]; k = "3 plus proches"; Z = np.column_stack([np.ones(N), x, FAM[k] @ x]); b = np.linalg.lstsq(Z, 2 - .5 * x - .6 * (W @ x), rcond=None)[0]; egal(b[1:], [-.5 - .6 * COM[k][0], -.6 * COM[k][1]], 1e-9)
# Quatorze matrices
R = {q: SEN[q]["T"] for q in Y}; assert [sum(z["pwx"] < .05 for z in R[q]) for q in Y] == [11, 13, 3]
v = {q: [NOM[z["c"].argmin()] for z in R[q]] for q in Y}; assert set(v["PME"]) <= {"SLX", "SDM"} and sum(s in ("SLX", "SDM") for s in v["industrie"]) == 13 and v["industrie"].count("SLX") == 12 and len(set(v["eau"])) == 3
assert all(z["tm"] < 0 and (z["t"] < 0).all() for q in ("PME", "industrie") for z in R[q]) and min(z["tm"] for z in R["eau"]) < 0 < max(z["tm"] for z in R["eau"])
egal([z for q in Y for z in (SEN[q]["te"], SEN[q]["sg"])], [-.84, .14, -1.31, .37, -.55, .86]); egal([min(z["tm"] for z in R["PME"]), max(z["tm"] for z in R["PME"])], [-1.22, -.63]); egal([min(z["tm"] for z in R["industrie"]), max(z["tm"] for z in R["industrie"])], [-1.87, -.93])
for k, a in {"Contiguïté": (1, 1, .43, .95), "3 plus proches": (.48, .84, .29, .77), "6 plus proches": (.77, .97, .36, .91), "10 plus proches": (.74, 1, .31, .95), "Seuil de 722 km": (.76, 1.31, .16, .92), "Distance inverse": (2.19, 1.75, .43, 1.52)}.items(): egal([COM[k][1], FAUX["SLX", k][0], FAUX["SAR", k][2], FAUX["SAR", k][0]], a)
r = [FAUX[t, k][0] for t in ("SLX", "SAR") for k in FN if k not in ("Seuil de 722 km", "Distance inverse")]; egal([min(r), max(r)], [.77, 1.17]); assert 53 < FAUX["SLX"] < 56 and 53 < FAUX["SAR"] < 56
i = FN.index("Seuil de 722 km"); t = R["eau"][i]; egal([t["c"].min(), R["eau"][0]["c"].min()], [62.2, 67.7], .051); assert NOM[t["c"].argmin()] == "SLX" and t["c"].min() == min(z["c"].min() for z in R["eau"]); egal(t["t"][1], -1.31); s = [VW[k][0][2] for k in FN]; assert np.argmax(s) == i; egal([s[i], s[0]], [.580, .509], 6e-4)
z = LEV["Seuil de 722 km"]; o = np.argsort(-z[0])[:3]; assert [nom[j] for j in o] == ["Tamanrasset", "Tindouf", "Adrar"]; egal(z[0][o], [.83, .73, .38]); egal([b[2] + b[4] for _, b in z[2]], [.36, -2.40, -1.30, -1.31])
# Examens
T = {("PME", "elle seule"): [.412, .380, .349, .303, .366, .414, .313], ("industrie", "elle seule"): [.698, .613, .565, .509, .488, .515, .480], ("eau", "elle seule"): [.482, .470, .497, .509, .457, .459, .467], ("PME", "et ses voisines"): [.426, .445, .376, .320, .360, .367, .316], ("industrie", "et ses voisines"): [.733, .828, .598, .523, .557, .601, .519], ("eau", "et ses voisines"): [.497, .453, .505, .534, .501, .500, .521]}
for q, w in T.items(): egal([rac(e) for e in VAL[q].values()], w, 6e-4)
for q, w in {"PME": (.030, .023, .039, .026, .050, .033), "industrie": (.061, .041, .084, .048, .122, .053), "eau": (-.012, .023, -.029, .031, -.046, .030)}.items(): egal([v for e in ("elle seule", "et ses voisines", "et toute sa zone") for v in GAIN[q, e]["SLX"][:2]], w, 6e-4)
for q, w in {"PME": (.078, .020), "industrie": (.228, .079)}.items(): z = VAL[q, "elle seule"]; d = z["moyenne"] ** 2 - z["SLX"] ** 2; egal([d.mean(), d.std(ddof=1) / math.sqrt(N)], w, 6e-4)
v = VAL["industrie", "elle seule"]["SAR"]; o = np.argsort(-np.abs(v))[:5]; assert {nom[j] for j in o} == {"Bechar", "Tipaza", "Constantine", "Bejaia", "Alger"}; egal([(v[o] ** 2).sum() / (v @ v), math.exp(v[nom.index("Bechar")]), math.exp(v[nom.index("Tipaza")]), math.exp(.303)], [.50, .28, 3.29, 1.35], .011)
z = SIM["SEM, force 0,7"]
for k, w in {"régression": (.68, .73, .77, .78), "SAR": (.55, .70, .78, .79), "SEM": (.52, .67, .75, .77)}.items(): egal([z[e][k] for e in ("elle seule", "et ses voisines", "et les voisines des voisines", "pays neuf (vérité)")], w)
for l, w in {0: (12, 16, 19, 22), .7: (40, 44, 29, 27), .9: (55, 59, 39, 32)}.items(): egal(list(GAR[l].values())[:4], w, .51)
# Corrigés
y = np.array([4, 5, 9, 10.]); m1 = (y.sum() - y) / 3; m2 = np.array([9.5, 9.5, 4.5, 4.5]); egal([rac(y - [5, 4, 10, 9]), rac(y - [9, 9, 5, 5]), rac(y - m1), rac(y - m2)], [1, 4.53, 3.40, 5.02]); egal(m1, [8, 7.67, 6.33, 6]); egal([3.40, 5.02 / 4.53], [3.4, 1.1], .02)
egal([.5 / .9, .3 / .3, 3 / 48, .7 / .0625], [.56, 1, .0625, 11.2]); egal([-.5 - .06, -.36, -.92 / -1.1], [-.56, -.36, .84]); egal([math.sqrt(1 - .36), math.sqrt(1 - .81)], [.8, .44])
print("Tous les nombres du chapitre 8 d'ECO5 et de ses corrigés sont confirmés.")
