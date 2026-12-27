"""ECO5, chapitre 1 : le détecteur de fumée. Indice de Moran des résidus : loi exacte, puissance, pièges. NumPy, environ une minute.
   Depuis la racine du dépôt :  python volumes/ECO5/code/01.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(501); Phi = lambda z: .5 * math.erfc(-z / math.sqrt(2))

class MORAN:
    """Test sur les résidus d'une régression. R cartes de chocs simulés donnent la loi exacte de l'indice, sans connaître ni beta ni sigma."""
    def __init__(s, W, X, R=9999): s.W, s.X = W, X; s.n, s.k = X.shape; Q = np.linalg.qr(X)[0]; s.M = np.eye(s.n) - Q @ Q.T; K = s.M @ W @ s.M; s.S = (K + K.T) / 2; q = s.n - s.k; t = np.trace(s.S); s.m = t / q; s.v = 2 * np.sum(s.S ** 2) / (q * (q + 2)) + t * t / (q * (q + 2)) - s.m ** 2; s.sd = math.sqrt(s.v); s.sim = np.sort(s.I(h.normal(size=(s.n, R))))
    def I(s, Y): E = s.M @ Y; return (E * (s.W @ E)).sum(0) / (E * E).sum(0)
    def z(s, Y): return (s.I(Y) - s.m) / s.sd
    def p(s, Y): return (1 + len(s.sim) - np.searchsorted(s.sim, s.I(Y) - 1e-12)) / (1 + len(s.sim))       # part des cartes au moins aussi ressemblantes

print("1. Quatre communes sur une route, y = (6, 4, 1, 1) (exemple inventé)"); L4 = np.array([[0, 1, 0, 0], [.5, 0, .5, 0], [0, .5, 0, .5], [0, 0, 1, 0]]); y4 = np.array([6., 4, 1, 1]); MAIN = {}
for t, x in (("constante", np.ones((4, 1))), ("constante et distance", np.column_stack([np.ones(4), [1., 2, 3, 4]]))): T = MORAN(L4, x); e = T.M @ y4; MAIN[t] = e, L4 @ e, float(T.I(y4)), T.m; print(f"   {t:<22} résidus {e.round(2)} ; moyennes des voisins {(L4 @ e).round(2)} ; indice {MAIN[t][2]:.3f} ; valeur attendue {T.m:.3f}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10]); XL = np.column_stack([X, W @ X[:, 1:]])
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}
MOD = {"constante": un[:, None], "+ urbanisation": X[:, :2], "+ analphabétisme": X, "+ les voisines (SLX)": XL}; TST = {k: MORAN(W, x) for k, x in MOD.items()}
def melange(T, y, R=9999): e = T.M @ y; E = np.array([h.permutation(e) for _ in range(R)]).T; return (1 + ((E * (W @ E)).sum(0) >= e @ W @ e - 1e-12).sum()) / (R + 1)
print("\n2. Trois études, un modèle de plus en plus riche"); ETU = {}
for q, y in Y.items():
    for k, T in TST.items(): ETU[q, k] = r = dict(I=float(T.I(y)), m=T.m, sd=T.sd, z=float(T.z(y)), pn=1 - Phi(float(T.z(y))), p=float(T.p(y)), pm=melange(T, y)); print(f"   {q:<10} {k:<22} indice {r['I']:5.2f} ; attendu {r['m']:.3f} ({r['sd']:.3f}) ; z {r['z']:5.2f} ; p normale {r['pn']:.3f}, exacte {r['p']:.3f}, mélange {r['pm']:.3f}")

print("\n3. La valeur attendue baisse quand le modèle grossit"); ATT = {}; S = lambda r, u: np.linalg.solve(np.eye(N) - r * W, u)
for j in (0, 2, 5, 10): V = [MORAN(W, np.column_stack([un, S(.7, h.normal(size=(N, j)))]), 9) for _ in range(300)]; ATT[j] = np.mean([v.m for v in V]), np.mean([v.sd for v in V]); print(f"   {j:>2} variables en taches : attendu {ATT[j][0]:.3f}, écart-type {ATT[j][1]:.3f} (naïf : {-1/47:.3f})")

print("\n4. Fausses alertes à 5 %, sans dépendance, 20 000 cartes"); K = 20000; FA = {}; T = TST["+ analphabétisme"]; T10 = MORAN(W, np.column_stack([un, S(.7, h.normal(size=(N, 10)))])); naif = lambda T, y: 1.645 < (T.I(y) + 1 / 47) / TST["constante"].sd
LOI = {"normale": lambda: h.normal(size=(N, K)), "très irrégulière (log-normale)": lambda: np.exp(h.normal(size=(N, K))), "petites wilayas agitées": lambda: h.normal(size=(N, K)) / np.sqrt(pop)[:, None], "un quart de la carte agité": None}
G = np.argsort(par_code(lire("algerie/points_48.csv"), "lat_centre"))[:12]; f = np.ones(N); f[G] = 4; LOI["un quart de la carte agité"] = lambda: h.normal(size=(N, K)) * f[:, None]
for t, g in LOI.items(): u = g(); FA[t] = [100 * np.mean(v) for v in (T.p(u) <= .05, naif(T, u), T10.p(u) <= .05, naif(T10, u))]; print(f"   chocs de loi {t:<32} 2 variables : exact {FA[t][0]:.1f} %, naïf {FA[t][1]:.1f} % ; 10 variables : exact {FA[t][2]:.1f} %, naïf {FA[t][3]:.1f} %")

print("\n5. Que voit le détecteur ? Part des cartes où p < 5 %, modèle avec les deux variables, 10 000 cartes"); K = 10000; y = Y["industrie"]; b = np.linalg.lstsq(X, y, rcond=None)[0]; s = math.sqrt(((y - X @ b) ** 2).mean()); mu = (X @ b)[:, None]; e = lambda: s * h.normal(size=(N, K)); x3 = S(.7, h.normal(size=(N, K))); x3 = (x3 - x3.mean(0)) / x3.std(0); xi = h.normal(size=(N, K)); PUI = {}
MON = {"rien": mu + e(), "erreurs dépendantes, 0,3": mu + S(.3, e()), "erreurs dépendantes, 0,5": mu + S(.5, e()), "erreurs dépendantes, 0,8": mu + S(.8, e()), "influence, 0,5 (SAR)": S(.5, mu + e()), "effet direct des voisines (SLX)": mu + (W @ X[:, 1:] @ b[1:])[:, None] + e(), "variable oubliée, en taches": mu + s * x3 + e(), "variable oubliée, sans tache": mu + s * xi + e(), "courbe prise pour une droite": mu + 1.5 * s * (((ana - ana.mean()) / ana.std()) ** 2)[:, None] + e(), "opposition entre voisins, -0,5": mu + S(-.5, e())}
for t, u in MON.items(): PUI[t] = 100 * np.mean(T.p(u) <= .05), np.median(T.I(u)); print(f"   {t:<34} {PUI[t][0]:3.0f} % ; indice médian {PUI[t][1]:.2f}")

print("\n6. Après un SAR, l'indice ordinaire est trompé : cartes SAR (rho = 0,5), résidus du SAR estimé"); om = np.linalg.eigvals(W).real; GR = np.linspace(-.99, .99, 397); ld = np.log(1 - GR[:, None] * om).sum(1)
def sar(Y): a, c = T.M @ Y, T.M @ (W @ Y); r = GR[:, None]; i = (ld[:, None] - N / 2 * np.log((a * a).sum(0) - 2 * r * (a * c).sum(0) + r * r * (c * c).sum(0))).argmax(0); return GR[i], a - GR[i] * c
r, E = sar(MON["influence, 0,5 (SAR)"]); I = (E * (W @ E)).sum(0) / (E * E).sum(0); APR = I.mean(), I.std(), 100 * np.mean((I - T.m) / T.sd > 1.645), 100 * np.mean((I - T.m) / T.sd < -1.645); print(f"   indice : moyenne {APR[0]:.3f}, écart-type {APR[1]:.3f} ; formule ordinaire : {T.m:.3f} et {T.sd:.3f} ; fausses alertes {APR[2]:.1f} % à droite, {APR[3]:.1f} % à gauche"); q95 = np.quantile(I, .95)
print("   Loi refaite par simulation, pour nos trois études :"); APS = {}
for q, y in Y.items():
    r0, e0 = sar(y[:, None]); i0 = float((e0 * (W @ e0)).sum() / (e0 * e0).sum()); u = y - r0 * (W @ y); bb = np.linalg.lstsq(X, u, rcond=None)[0]; ss = math.sqrt(((u - X @ bb) ** 2).mean()); _, E = sar(S(r0[0], (X @ bb)[:, None] + ss * h.normal(size=(N, 9999)))); Is = (E * (W @ E)).sum(0) / (E * E).sum(0); APS[q] = float(r0[0]), i0, (i0 - T.m) / T.sd, (1 + (Is >= i0).sum()) / 10000; print(f"   {q:<10} rho {r0[0]:.2f} ; indice {i0:.3f} ; z ordinaire {APS[q][2]:.2f} ; p refaite {APS[q][3]:.2f}")
u = S(.5, mu + S(.5, e())); r, E = sar(u); I2 = (E * (W @ E)).sum(0) / (E * E).sum(0); APR += (100 * np.mean((I2 - T.m) / T.sd > 1.645), 100 * np.mean(I2 > q95)); print(f"   un SAR avec en plus des erreurs dépendantes (0,5) : le test ordinaire le voit dans {APR[4]:.0f} % des cartes, le test refait dans {APR[5]:.0f} %")

print("\n7. Où est la fumée ? Emploi industriel, modèle avec les deux variables"); e = T.M @ Y["industrie"]; e = e / math.sqrt(e @ e / N); loc = e * (W @ e); o = np.argsort(-loc); LOC = e, loc; print("   contributions les plus fortes :", ", ".join(f"{nom[i]} {loc[i]:.2f}" for i in o[:6]), f"; somme / 48 = {loc.mean():.3f}"); print("   les plus négatives :", ", ".join(f"{nom[i]} {loc[i]:.2f}" for i in o[-4:][::-1])); print(f"   les 10 plus fortes font {100*loc[o[:10]].sum()/loc.sum():.0f} % du total")
g = T.M @ (W @ X[:, 1:] @ b[1:]); g2 = s * T.M @ x3; FOR = g.std() / s, (g2.std(0)).mean() / s, float(T.I(g[:, None])[0]); print(f"\n8. Pourquoi l'effet direct est-il invisible ? Une fois X retiré, il ne reste de WX que {FOR[0]:.2f} écart-type de choc (indice {FOR[2]:.2f}), contre {FOR[1]:.2f} pour la variable oubliée")
