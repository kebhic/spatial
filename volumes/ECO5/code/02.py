"""ECO5, chapitre 2 : la pente sous les pieds. Tests du multiplicateur de Lagrange pour le SEM, le SAR et les deux ensemble. NumPy, quelques secondes.
   Depuis la racine du dépôt :  python volumes/ECO5/code/02.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(502); K1, K2 = 3.841459, 5.991465                               # seuils à 5 % du khi-deux, 1 et 2 degrés
P1 = lambda v: math.erfc(math.sqrt(max(v, 0) / 2)); P2 = lambda v: math.exp(-v / 2)                       # probabilités critiques, 1 et 2 degrés

class LM:
    """Trois tests au pied de la colline : on n'estime que la régression ordinaire. Y peut contenir plusieurs cartes, une par colonne."""
    def __init__(s, W, X): s.W, s.X = W, X; s.n, s.k = X.shape; s.Q = np.linalg.qr(X)[0]; s.T = np.sum(W * W) + np.sum(W * W.T)
    def M(s, Y): return Y - s.Q @ (s.Q.T @ Y)
    def __call__(s, Y):
        E = s.M(Y); s2 = (E * E).mean(0); F = Y - E; G = s.M(s.W @ F); D = (G * G).sum(0) / s2
        dl = (E * (s.W @ E)).sum(0) / s2; dr = (E * (s.W @ Y)).sum(0) / s2; pur = dr - dl                    # pentes ; la différence est e'W(Xb)/s2
        dd = np.where(D > 1e-9, D, np.nan); return dict(dl=dl, dr=dr, T=s.T, D=D, err=dl ** 2 / s.T, lag=dr ** 2 / (D + s.T), deux=dl ** 2 / s.T + pur ** 2 / dd)

print("1. Quatre communes sur une route, y = (6, 4, 1, 1) (exemple inventé)"); L4 = np.array([[0, 1, 0, 0], [.5, 0, .5, 0], [0, .5, 0, .5], [0, 0, 1, 0]]); y4 = np.array([6., 4, 1, 1]); MAIN = {}
for t, x in (("constante", np.ones((4, 1))), ("constante et distance", np.column_stack([np.ones(4), [1., 2, 3, 4]]))): MAIN[t] = q = LM(L4, x)(y4); print(f"   {t:<22} pente lambda {q['dl']:.2f}, pente rho {q['dr']:.2f} ; T = {q['T']:.2f}, D = {q['D']:.2f} ; LM erreurs {q['err']:.2f}, LM influence {q['lag']:.2f}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10]); XL = np.column_stack([X, W @ X[:, 1:]])
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}
S = lambda r, u: np.linalg.solve(np.eye(N) - r * W, u); MOD = {"constante": un[:, None], "deux variables": X, "et leurs voisines": XL}; TST = {k: LM(W, x) for k, x in MOD.items()}

print("\n2. Trois études : statistique, puis probabilité critique (khi-deux ; simulée avec les coefficients estimés, 9 999 cartes)"); ETU = {}
for q, y in Y.items():
    for m, t in TST.items():
        r = t(y); F = y - t.M(y); s = math.sqrt((t.M(y) ** 2).mean()); z = t(F[:, None] + s * h.normal(size=(N, 9999))); ETU[q, m] = r = {k: float(v) for k, v in r.items()}
        for k in ("err", "lag", "deux"): r["p" + k] = P2(r[k]) if k == "deux" else P1(r[k]); r["s" + k] = (1 + (z[k] >= r[k] - 1e-9).sum()) / 10000
        print(f"   {q:<10} {m:<18} " + " ; ".join(f"{n} {r[k]:5.2f} ({r['p'+k]:.3f}, {r['s'+k]:.3f})" for k, n in (("err", "erreurs"), ("lag", "influence"), ("deux", "les deux")) if not (m == "constante" and k == "deux")) + f" ; T {r['T']:.1f}, D {r['D']:.1f}")

print("\n3. La colline entière : la parabole posée au pied annonce-t-elle le sommet ?"); om = np.linalg.eigvals(W).real; GR = np.linspace(-.95, .95, 1901); ld = np.log(1 - GR[:, None] * om).sum(1); COL = {}
def colline(y, X, lag):                                                                                      # log-vraisemblance concentrée, nulle au pied
    o = []
    for r, l in zip(GR, ld):
        B = np.eye(N) - r * W; Z = X if lag else B @ X; u = B @ y; u = u - Z @ np.linalg.lstsq(Z, u, rcond=None)[0]; o.append(l - N / 2 * math.log(u @ u))
    return np.array(o) - o[950]
for q, y in Y.items():
    for k, lag in (("err", False), ("lag", True)): c = colline(y, X, lag); i = c.argmax(); r = ETU[q, "deux variables"]; COL[q, k] = c, GR[i], 2 * c[i]; print(f"   {q:<10} {'influence' if lag else 'erreurs':<10} sommet en {GR[i]:5.2f} ; double du gain réel {2*c[i]:5.2f} ; annoncé par la pente (LM) {r[k]:5.2f}")

print("\n4. Onze mondes, 10 000 cartes : part des cartes où chaque test sonne (5 %), modèle avec les deux variables"); K = 10000; t = TST["deux variables"]; y = Y["industrie"]; b = np.linalg.lstsq(X, y, rcond=None)[0]; s = math.sqrt(((y - X @ b) ** 2).mean()); mu = (X @ b)[:, None]; e = lambda: s * h.normal(size=(N, K)); x3 = S(.7, h.normal(size=(N, K))); x3 = (x3 - x3.mean(0)) / x3.std(0); PUI = {}
MON = {"rien": mu + e(), "erreurs dépendantes, 0,3": mu + S(.3, e()), "erreurs dépendantes, 0,5": mu + S(.5, e()), "influence, 0,3": S(.3, mu + e()), "influence, 0,5": S(.5, mu + e()), "les deux, 0,3 et 0,3": S(.3, mu + S(.3, e())), "effet direct des voisines (SLX)": mu + (W @ X[:, 1:] @ b[1:])[:, None] + e(), "variable oubliée, en taches": mu + s * x3 + e(), "influence, variables deux fois plus fortes": S(.5, X[:, :1] * b[0] + 2 * X[:, 1:] @ b[1:, None] + e()), "erreurs 0,5, variables deux fois plus fortes": X[:, :1] * b[0] + 2 * X[:, 1:] @ b[1:, None] + S(.5, e()), "opposition, -0,5": mu + S(-.5, e())}
def bilan(u): z = t(u); a, c = z["err"] > K1, z["lag"] > K1; return [100 * v for v in (a.mean(), c.mean(), (z["deux"] > K2).mean(), (a & c).mean(), (z["lag"] > z["err"])[a | c].mean())]
for n, u in MON.items(): PUI[n] = v = bilan(u); print(f"   {n:<42} erreurs {v[0]:3.0f} % ; influence {v[1]:3.0f} % ; les deux ensemble {v[2]:3.0f} % ; ils sonnent tous deux {v[3]:3.0f} % ; si l'un sonne, « influence » est le plus grand {v[4]:3.0f} %")

print("\n5. Fausses alertes au seuil de 5 %, 20 000 cartes"); K = 20000; G = np.argsort(par_code(lire("algerie/points_48.csv"), "lat_centre"))[:12]; f = np.ones(N); f[G] = 4; FA = {}; T10 = LM(W, np.column_stack([un, S(.7, h.normal(size=(N, 10)))]))
A = np.tril(W + W.T, -1)                                                                                     # chaque couple de voisines une seule fois
def mesuree(t, Y): E = t.M(Y); g = E * (A @ E); return g.sum(0) ** 2 / (g * g).sum(0)                         # pente divisée par sa secousse mesurée, et non supposée
LOI = {"normale": lambda: h.normal(size=(N, K)), "très irrégulière (log-normale)": lambda: np.exp(h.normal(size=(N, K))), "petites wilayas agitées": lambda: h.normal(size=(N, K)) / np.sqrt(pop / pop.mean())[:, None], "quart sud, 4 fois plus agité": lambda: h.normal(size=(N, K)) * f[:, None]}
for n, g in LOI.items(): u = g(); u = u / u.std() * s; z, z10 = t(mu + u), T10(u); FA[n] = [100 * np.mean(v) for v in (z["err"] > K1, z["lag"] > K1, z["deux"] > K2, mesuree(t, mu + u) > K1, z10["err"] > K1, z10["dl"] / math.sqrt(t.T) > 1.645)]; print(f"   chocs de loi {n:<32} erreurs {FA[n][0]:4.1f} %, influence {FA[n][1]:4.1f} %, les deux {FA[n][2]:4.1f} % ; erreurs, secousse mesurée {FA[n][3]:4.1f} % ; avec 10 variables {FA[n][4]:4.1f} %")
z = t(mu + s * h.normal(size=(N, K))); PEN = z["dl"].mean(), z["dl"].std(), math.sqrt(t.T), z["dr"].mean(), z["dr"].std(), math.sqrt(t.T + float(np.median(z["D"]))); print(f"   pente lambda sans dépendance : moyenne {PEN[0]:.2f}, secousse {PEN[1]:.2f}, formule {PEN[2]:.2f} ; pente rho : {PEN[3]:.2f}, {PEN[4]:.2f}, {PEN[5]:.2f}")
MES = 100 * np.mean(mesuree(t, MON["erreurs dépendantes, 0,5"]) > K1); print(f"   le test à secousse mesurée voit des erreurs dépendantes (0,5) dans {MES:.0f} % des cartes ; pour les trois études : " + ", ".join(f"{q} {P1(float(mesuree(t, y[:, None])[0])):.3f}" for q, y in Y.items())); PMES = {q: P1(float(mesuree(t, y[:, None])[0])) for q, y in Y.items()}

print("\n6. Après un SAR : reste-t-il une dépendance des erreurs ? (Anselin, 1988)"); tab = []
for r in GR: A1 = W @ np.linalg.inv(np.eye(N) - r * W); tab.append((np.sum(W.T * A1) + np.sum(W * A1), np.sum(A1.T * A1) + np.sum(A1 * A1), np.trace(A1)))
tab = np.array(tab)
def apres(Y):                                                                                                # estime le SAR, puis teste ses erreurs : la secousse tient compte de rho estimé
    a, c = t.M(Y), t.M(W @ Y); i = (ld[:, None] - N / 2 * np.log((a * a).sum(0) - 2 * GR[:, None] * (a * c).sum(0) + GR[:, None] ** 2 * (c * c).sum(0))).argmax(0); r = GR[i]; E = a - r * c; s2 = (E * E).mean(0); U = Y - r * (W @ Y); F = U - t.M(U)
    croise, trA, tr1 = tab[i].T; g = np.empty(Y.shape[1])
    for j in np.unique(i): k = i == j; A1 = W @ np.linalg.inv(np.eye(N) - GR[j] * W); m = t.M(A1 @ F[:, k]); g[k] = (m * m).sum(0)
    info = trA + g / s2 - 2 * tr1 ** 2 / N; return r, ((E * (W @ E)).sum(0) / s2) ** 2 / (t.T - croise ** 2 / info)     # 1 / info : variance de rho estimé
APS = {}
for q, y in Y.items(): r, v = apres(y[:, None]); APS[q] = float(r[0]), float(v[0]), P1(float(v[0])); print(f"   {q:<10} rho {r[0]:.2f} ; LM {v[0]:.2f} ; p {APS[q][2]:.2f}")
K = 4000; APR = [100 * np.mean(apres(u)[1] > K1) for u in (S(.5, mu + s * h.normal(size=(N, K))), S(.5, mu + S(.5, s * h.normal(size=(N, K)))))]; print(f"   SAR juste (0,5) : fausses alertes {APR[0]:.1f} % ; avec en plus des erreurs dépendantes (0,5) : il sonne dans {APR[1]:.0f} % des cartes")

print("\n7. Le plus grand des deux a-t-il raison ? Écart « influence moins erreurs » observé, et ce que donneraient 10 000 cartes d'un SEM ou d'un SAR estimés sur les mêmes données"); K = 10000; ECA = {}
for q, y in Y.items():
    r = ETU[q, "deux variables"]; d = r["lag"] - r["err"]; o = []
    for k in ("err", "lag"): g = COL[q, k][1]; B = np.eye(N) - g * W; Z = B @ X if k == "err" else X; u = B @ y; bb = np.linalg.lstsq(Z, u, rcond=None)[0]; ss = math.sqrt(((u - Z @ bb) ** 2).mean()); m0 = (X @ bb)[:, None]; v = ss * h.normal(size=(N, K)); w = t(m0 + S(g, v) if k == "err" else S(g, m0 + v)); i = w["lag"] - w["err"]; o += [100 * np.mean(i >= d), 100 * np.mean(i > 0)]
    ECA[q] = [d] + o; print(f"   {q:<10} écart {d:5.2f} ; un SEM fait au moins autant dans {o[0]:.0f} % des cartes (écart positif : {o[1]:.0f} %) ; un SAR dans {o[2]:.0f} % (positif : {o[3]:.0f} %)")

print("\n8. Qui fait pencher le sol ? Emploi industriel, part de chaque wilaya dans les deux morceaux de la pente"); y = Y["industrie"]; e = t.M(y); s2 = e @ e / N; F = y - e; v = W @ F; PART = e * (W @ e) / s2, e * (v - v.mean()) / s2
for n, p in zip(("erreurs (e'We)", "caractéristiques des voisines (e'Wŷ)"), PART): o = np.argsort(-p); print(f"   {n:<38} total {p.sum():5.2f} ; " + ", ".join(f"{nom[i]} {p[i]:.1f}" for i in o[:5]) + " ... " + ", ".join(f"{nom[i]} {p[i]:.1f}" for i in o[-3:][::-1]))
R2 = {}
for q, y in Y.items(): e = t.M(y); g = t.M(W @ (y - e)); R2[q] = N * (e @ g) ** 2 / ((e @ e) * (g @ g)); print(f"   {q:<10} n fois le R2 de l'ajout de Wŷ : {R2[q]:.2f} ; « les deux » moins « erreurs » : {ETU[q, 'deux variables']['deux'] - ETU[q, 'deux variables']['err']:.2f}")
print("   Le test à secousse mesurée dépend de l'ordre des wilayas ; p sur 1 000 ordres tirés au hasard (5 %, médiane, 95 %) :"); ORD = {}
for q, y in Y.items():
    e = t.M(y); o = []
    for _ in range(1000): i = h.permutation(N); g = e[i] * (np.tril((W + W.T)[np.ix_(i, i)], -1) @ e[i]); o.append(P1(g.sum() ** 2 / (g * g).sum()))
    ORD[q] = np.quantile(o, [.05, .5, .95]); print(f"   {q:<10} " + ", ".join(f"{v:.3f}" for v in ORD[q]))
