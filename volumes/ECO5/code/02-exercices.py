"""Recalcule les nombres du chapitre 2 d'ECO5 et de ses corrigés.   python volumes/ECO5/code/02-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("02.py")))
MAIN, ETU, COL, PUI, FA, MES, APS, APR, ECA, PART, R2, ORD, TST, W, X, Y, L4, LM, nom, P1, P2, S, apres = (g[q] for q in "MAIN ETU COL PUI FA MES APS APR ECA PART R2 ORD TST W X Y L4 LM nom P1 P2 S apres".split()); h = np.random.default_rng(25); N = 48; t = TST["deux variables"]
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# À la main, et exercice 6
y = np.array([6., 4, 1, 1]); Z = np.column_stack([np.ones(4), [1., 2, 3, 4]]); e = np.array([.3, .1, -1.1, .7]); F = y - e; egal(F, [5.7, 3.9, 2.1, .3], 1e-9); egal(Z.T @ e, 0, 1e-9); egal(L4 @ y, [4, 3.5, 2.5, 1], 1e-9); egal([e @ L4 @ e, e @ L4 @ y, e @ e / 4], [-1.22, -.5, .45], 1e-9); q = MAIN["constante et distance"]; egal([q[k] for k in ("dl", "dr", "T", "D", "err", "lag", "deux")], [-2.71, -1.11, 5.5, 1.44, 1.34, .18, 3.11]); egal([np.sum(L4 ** 2), np.sum(L4 * L4.T)], [3, 2.5], 1e-9)
v = L4 @ F; egal(v, [3.9, 3.9, 2.1, 2.1], 1e-9); egal(e @ v, .72, 1e-9); c = np.linalg.lstsq(Z, v, rcond=None)[0]; r = v - Z @ c; egal(c[1], -.72, 1e-9); egal(r, [-.18, .54, -.54, .18], 1e-9); egal([r @ r, .72 / .45, 1.6 ** 2 / 1.44], [.648, 1.6, 1.78]); q = MAIN["constante"]; egal(q["err"], q["lag"], 1e-9)
# Propositions : pentes (dérivées numériques), secousses (simulation), Moran, différence, R2, inégalités
y = Y["industrie"]; z = t(y); e = t.M(y); F = y - e; s2 = e @ e / N
def ll(r, l): A, B = np.eye(N) - r * W, np.eye(N) - l * W; u = B @ (A @ y - F); return np.linalg.slogdet(A)[1] + np.linalg.slogdet(B)[1] - u @ u / (2 * s2)
d = 1e-5; egal([(ll(d, 0) - ll(-d, 0)) / (2 * d), (ll(0, d) - ll(0, -d)) / (2 * d)], [z["dr"], z["dl"]], 1e-4); eps = h.normal(size=(N, 400000)); s = math.sqrt(s2); a = (eps * (W @ eps)).sum(0); b = eps.T @ t.M(W @ F) / s; egal([a.var() / t.T, b.var() / z["D"], np.corrcoef(a, b)[0, 1]], [1, 1, 0], .02); egal(z["err"], N ** 2 * (e @ W @ e / (e @ e)) ** 2 / t.T, 1e-9); egal(z["dr"] - z["dl"], e @ W @ F / s2, 1e-9)
for q in Y: r = ETU[q, "deux variables"]; egal(R2[q], r["deux"] - r["err"], 1e-9); assert r["deux"] >= max(r["err"], r["lag"]); r = ETU[q, "constante"]; egal(r["err"], r["lag"], 1e-9); assert all(abs(ETU[q, m]["p" + k] - ETU[q, m]["s" + k]) < .05 for m in ("deux variables", "et leurs voisines") for k in ("err", "lag", "deux"))
i0 = z["dl"] / t.T; u = F + s * h.normal(size=N)                                                          # exercice 7 (d) : égalité quand les deux morceaux annoncent le même rho
T_, D_ = 50., 31.; dl = .2 * T_; g2 = .2 * D_; egal((dl + g2) ** 2 / (T_ + D_), dl ** 2 / T_ + g2 ** 2 / D_, 1e-9)
# Tableaux
V = {("PME", 0): [.03, .87, 1.51, .22, 7.57, .02], ("PME", 1): [1.88, .17, 1.46, .23, 1.94, .38], ("industrie", 0): [5.65, .017, 10.91, .001, 11.41, .003], ("industrie", 1): [3.52, .060, 4.98, .026, 5.73, .057], ("eau", 0): [5.09, .024, 5.88, .015, 6.35, .042], ("eau", 1): [3.06, .080, 4.15, .042, 6.91, .032]}
for (q, m), w in V.items(): r = ETU[q, ("deux variables", "et leurs voisines")[m]]; egal([r[k] for k in ("err", "lag", "deux")], w[::2]); egal([r["p" + k] for k in ("err", "lag", "deux")], w[1::2], 5.1e-3 if q == "PME" else 6e-4)
egal(R2["PME"], 7.54); egal([v for q in ("industrie", "eau") for k in ("err", "lag") for v in (COL[q, k][2], COL[q, k][1])], [6.90, .53, 10.89, .52, 4.91, .44, 5.00, .41]); assert all((COL[q, k][2] > 3.84) == (ETU[q, "deux variables"][k] > 3.84) for q in Y for k in ("err", "lag"))
T6 = {"rien": [4, 5, 5], "erreurs dépendantes, 0,3": [18, 16, 16], "erreurs dépendantes, 0,5": [53, 48, 49], "influence, 0,3": [18, 31, 26], "influence, 0,5": [52, 78, 71], "les deux, 0,3 et 0,3": [62, 71, 64], "effet direct des voisines (SLX)": [3, 32, 74], "variable oubliée, en taches": [39, 37, 34]}
for k, w in T6.items(): egal(PUI[k][:3], w, .51)
egal([PUI[k][4] for k in ("erreurs dépendantes, 0,5", "erreurs 0,5, variables deux fois plus fortes", "influence, 0,5", "influence, variables deux fois plus fortes", "variable oubliée, en taches")], [32, 19, 86, 98, 41], .51); q = PUI["rien"]; egal(q[0] + q[1] - q[3], 7, .6)
egal([v for q in FA.values() for v in q[:3]], [4.0, 4.7, 4.5, 2.4, 3.7, 3.6, 6.7, 9.9, 14.1, 14.3, 16.5, 21.8], .06); egal([FA["quart sud, 4 fois plus agité"][3], FA["normale"][4]], [3.3, 12.1], .06); egal(ORD["industrie"][[0, 2]], [.008, .060], 6e-4); egal(ORD["eau"][[0, 2]], [.022, .124], 6e-4)
egal(APR, [5.6, 24], .51); egal([v for q in Y for v in APS[q]], [.25, 5.87, .02, .52, 1.24, .27, .41, .17, .68]); egal([ECA[q][k] for q in ("industrie", "eau") for k in (0, 1, 3)], [5.3, 2, 20, .8, 22, 27], .51)
y = Y["PME"]; u = y - APS["PME"][0] * (W @ y); e = t.M(u); assert e @ W @ e < 0
# Carte de la pente : les phrases du texte
y = Y["industrie"]; e = t.M(y); v = W @ (y - e); v = v - v.mean(); w = nom.index; assert all(e[w(k)] > 0 and v[w(k)] > 0 for k in ("Boumerdes", "Bejaia")) and e[w("Bechar")] < 0 and v[w("Bechar")] < 0; assert {nom[i] for i in np.argsort(-PART[1])[:4]} == {"Bechar", "Boumerdes", "Tipaza", "Bejaia"} and nom[PART[1].argmin()] == "Tiaret"
# Corrigés 1, 3, 4
egal([100 / 50, 324 / 81, 2 + 64 / 31, 6 / 9, 36 / 18], [2, 4, 4.06, .67, 2]); egal([48 ** 2 / t.T, math.sqrt(3.84 / 110), 110 * .04], [110, .19, 4.4], .4); egal(math.sqrt(3.84 / 110), .19); egal([t.T, P1(3.8415), P2(5.9915)], [20.9, .05, .05], .06)
print("Tous les nombres du chapitre 2 d'ECO5 et de ses corrigés sont confirmés.")
