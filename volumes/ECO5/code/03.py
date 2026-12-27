"""ECO5, chapitre 3 : le casque antibruit. Versions robustes des tests du multiplicateur de Lagrange. NumPy, moins d'une minute.
   Depuis la racine du dépôt :  python volumes/ECO5/code/03.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(503); K1, K2 = 3.841459, 5.991465; P1 = lambda v: math.erfc(math.sqrt(max(v, 0) / 2))
NOMS = ("err", "lag", "rerr", "rlag"); TITRE = dict(err="erreurs", lag="influence", rerr="erreurs, robuste", rlag="influence, robuste")

class LM:
    """Quatre tests après une régression ordinaire : deux simples, deux robustes. Y peut contenir plusieurs cartes, une par colonne."""
    def __init__(s, W, X): s.W, s.X = W, X; s.n, s.k = X.shape; s.Q = np.linalg.qr(X)[0]; s.T = np.sum(W * W) + np.sum(W * W.T); s.hi = (s.Q ** 2).sum(1)
    def M(s, Y): return Y - s.Q @ (s.Q.T @ Y)
    def __call__(s, Y):
        E = s.M(Y); s2 = (E * E).mean(0); G = s.M(s.W @ (Y - E)); D = np.maximum((G * G).sum(0) / s2, 1e-12); T = s.T
        dl = (E * (s.W @ E)).sum(0) / s2; dr = (E * (s.W @ Y)).sum(0) / s2; g = dr - dl; r2 = g * g / D / s.n; hi = s.hi[:, None] if Y.ndim > 1 else s.hi
        z = (E * G / (1 - hi)); t = (E * G).sum(0) / np.sqrt((G * G).sum(0)) / np.sqrt((E * E).sum(0) * (1 - r2) / (s.n - s.k - 1))      # t : le même test, en ajoutant Wŷ à la régression
        return dict(dl=dl, dr=dr, D=D, T=T, err=dl ** 2 / T, lag=dr ** 2 / (T + D), rlag=g * g / D, rerr=(dl - T / (T + D) * dr) ** 2 * (T + D) / (T * D), t=t, blanc=(E * G).sum(0) ** 2 / (z * z).sum(0), G=G, E=E, part=D / (T + D))
def verdict(z):                                                                                              # règle classique : 0 régression, 1 SEM, 2 SAR, 3 indécis
    a, c, ra, rc = (z[k] > K1 for k in NOMS); deux = a & c; v = np.where(a & ~c, 1, np.where(c & ~a, 2, 0)); return np.where(deux, np.where(ra & ~rc, 1, np.where(rc & ~ra, 2, np.where(ra & rc, np.where(z["rerr"] > z["rlag"], 1, 2), 3))), v)

print("1. Quatre communes sur une route, y = (6, 4, 1, 1) (exemple inventé)"); L4 = np.array([[0, 1, 0, 0], [.5, 0, .5, 0], [0, .5, 0, .5], [0, 0, 1, 0]]); y4 = np.array([6., 4, 1, 1]); MAIN = q = LM(L4, np.column_stack([np.ones(4), [1., 2, 3, 4]]))(y4)
print("   " + " ; ".join(f"{TITRE[k]} {q[k]:.2f}" for k in NOMS) + f" ; les deux ensemble {q['err']+q['rlag']:.2f} = {q['lag']+q['rerr']:.2f} ; part audible {q['part']:.2f}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10]); XL = np.column_stack([X, W @ X[:, 1:]])
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}
S = lambda r, u: np.linalg.solve(np.eye(N) - r * W, u); MOD = {"constante": un[:, None], "deux variables": X, "et leurs voisines": XL}; TST = {k: LM(W, x) for k, x in MOD.items()}


print("\n2. Trois études : statistique et probabilité critique ; part audible D / (T + D)"); ETU = {}
for q, y in Y.items():
    for m in ("deux variables", "et leurs voisines"): r = TST[m](y); ETU[q, m] = r; print(f"   {q:<10} {m:<18} " + " ; ".join(f"{TITRE[k]} {r[k]:5.2f} ({P1(float(r[k])):.3f})" for k in NOMS) + f" ; part {r['part']:.2f} ; verdict {('régression', 'SEM', 'SAR', 'indécis')[int(verdict(r))]}")

y = Y["industrie"]; b = np.linalg.lstsq(X, y, rcond=None)[0]; s = math.sqrt(((y - X @ b) ** 2).mean()); mu = (X @ b)[:, None]; t = TST["deux variables"]
def monde(K, l=0, r=0, th=0, f=1, W=W, mu=mu, lent=None):
    n = len(mu); A = np.eye(n); e = s * h.normal(size=(n, K)) * (1 if lent is None else lent[:, None]); e = np.linalg.solve(A - l * W, e) if l else e; m = b[0] + f * (mu - b[0]); m = m + th * (W @ (mu - b[0])); return np.linalg.solve(A - r * W, m + e) if r else m + e
part = lambda z, ks=NOMS: [100 * np.mean(z[k] > K1) for k in ks]
print("\n3. Le casque marche-t-il ? Part des cartes où chaque test sonne, 10 000 cartes de 48 wilayas"); K = 10000; PUI = {}; VER = {}
x3 = S(.7, h.normal(size=(N, K))); x3 = (x3 - x3.mean(0)) / x3.std(0)
MON = {"rien": monde(K), "erreurs 0,3": monde(K, .3), "erreurs 0,5": monde(K, .5), "erreurs 0,8": monde(K, .8), "influence 0,3": monde(K, 0, .3), "influence 0,5": monde(K, 0, .5), "influence 0,8": monde(K, 0, .8), "les deux 0,3 et 0,3": monde(K, .3, .3), "effet direct des voisines": monde(K, th=1), "variable oubliée, en taches": monde(K) + s * x3}
for n, u in MON.items(): z = t(u); PUI[n] = part(z); v = verdict(z); VER[n] = [100 * np.mean(v == j) for j in range(4)]; print(f"   {n:<28} " + " ; ".join(f"{TITRE[k]} {p:3.0f} %" for k, p in zip(NOMS, PUI[n])) + " | règle : " + ", ".join(f"{m} {p:.0f} %" for m, p in zip(("régression", "SEM", "SAR", "indécis"), VER[n])))

print("\n4. Dix copies de l'Algérie : 480 territoires, mêmes variables, 3 000 cartes"); W10 = np.kron(np.eye(10), W); X10 = np.tile(X, (10, 1)); t10 = LM(W10, X10); m10 = np.tile(mu, (10, 1)); K = 3000; GRA = {}
for n, l, r, th in (("rien", 0, 0, 0), ("erreurs 0,3", .3, 0, 0), ("erreurs 0,5", .5, 0, 0), ("erreurs 0,8", .8, 0, 0), ("influence 0,3", 0, .3, 0), ("influence 0,5", 0, .5, 0), ("influence 0,8", 0, .8, 0), ("effet direct des voisines", 0, 0, 1)): z = t10(monde(K, l, r, th, W=W10, mu=m10)); v = verdict(z); GRA[n] = part(z) + [100 * np.mean(v == j) for j in range(4)]; print(f"   {n:<28} " + " ; ".join(f"{TITRE[k]} {p:3.0f} %" for k, p in zip(NOMS, GRA[n])) + " | règle : " + ", ".join(f"{m} {p:.0f} %" for m, p in zip(("régression", "SEM", "SAR", "indécis"), GRA[n][4:])))

print("\n5. Le bruit monte : fausses alertes de chaque test quand le voisin parle de plus en plus fort"); K = 6000; NIV = [0, .1, .2, .3, .4, .5, .6, .7, .8]; BRU = {("err", n): [] for n in (48, 480)} | {("lag", n): [] for n in (48, 480)}
for v in NIV:
    for n, tt, w, m, k in ((48, t, W, mu, K), (480, t10, W10, m10, 1500)): BRU["lag", n].append(part(tt(monde(k, l=v, W=w, mu=m)), ("lag", "rlag"))); BRU["err", n].append(part(tt(monde(k, r=v, W=w, mu=m)), ("err", "rerr")))
for (k, n), v in BRU.items(): print(f"   {n:>3} territoires, test {'de l influence, bruit lambda' if k == 'lag' else 'des erreurs, bruit rho      '} : simple " + " ".join(f"{a:3.0f}" for a, _ in v) + " ; robuste " + " ".join(f"{c:3.0f}" for _, c in v))

print("\n6. Le prix du casque : puissance sans aucun bruit, selon la part audible (rho = 0,5 ; variables f fois plus fortes)"); K = 6000; PRI = {}
for f in (.25, .5, 1, 2): z = t(monde(K, r=.5, f=f)); z0 = t(monde(K, f=f)); PRI[f] = [np.median(z0["part"])] + part(z, ("lag", "rlag")); print(f"   f = {f:<4} part audible {PRI[f][0]:.2f} ; simple {PRI[f][1]:.0f} %, robuste {PRI[f][2]:.0f} %")
PRE = {}
for q, y in Y.items():                                                                                       # la même question avec les coefficients de chaque étude
    c = np.linalg.lstsq(X, y, rcond=None)[0]; m = X @ c; sg = math.sqrt(((y - m) ** 2).mean()); u = S(.5, m[:, None] + sg * h.normal(size=(N, K))); PRE[q] = [float(ETU[q, "deux variables"]["part"])] + part(t(u), ("lag", "rlag")); print(f"   {q:<10} part audible {PRE[q][0]:.2f} ; si rho valait 0,5 : simple {PRE[q][1]:.0f} %, robuste {PRE[q][2]:.0f} % ; il faudrait {1/PRE[q][0]:.0f} fois plus d'information")

print("\n7. Un test exact et un test qui résiste aux chocs inégaux, sans dépendance, 20 000 cartes (5 % attendu)"); K = 20000; T44 = 2.015368; G = np.argsort(par_code(lire("algerie/points_48.csv"), "lat_centre"))[:12]; ag = np.ones(N); ag[G] = 4; FA = {}
for n, u in (("chocs normaux", monde(K)), ("petites wilayas agitées", monde(K, lent=1 / np.sqrt(pop / pop.mean()))), ("quart sud, 4 fois plus agité", monde(K, lent=ag))): z = t(u); FA[n] = part(z) + [100 * np.mean(abs(z["t"]) > T44), 100 * np.mean(z["blanc"] > K1)]; print(f"   {n:<30} " + " ; ".join(f"{TITRE[k]} {p:4.1f} %" for k, p in zip(NOMS, FA[n])) + f" ; test t {FA[n][4]:.1f} % ; secousse mesurée {FA[n][5]:.1f} %")
MES = 100 * np.mean(t(MON["influence 0,5"])["blanc"] > K1); print(f"   avec rho = 0,5, le test à secousse mesurée sonne dans {MES:.0f} % des cartes"); BL = {q: (float(t(y)["t"]), P1(float(t(y)["blanc"]))) for q, y in Y.items()}; print("   trois études : " + " ; ".join(f"{q} t = {v[0]:.2f}, p à secousse mesurée {v[1]:.3f}" for q, v in BL.items()))

print("\n8. Où entend-on l'influence ? Emploi industriel : ce que Wŷ apporte de neuf, et les résidus"); r = ETU["industrie", "deux variables"]; m, e = r["G"], r["E"]; m, e = m / m.std(), e / e.std(); COR = float(np.mean(m * e)); pr = m * e; o = np.argsort(-pr); CAR = m, e; print(f"   corrélation {COR:.2f} ; 48 r² = {48*COR**2:.2f} ; ajout fort : " + ", ".join(f"{nom[i]} {m[i]:.1f}" for i in np.argsort(-m)[:4]) + " ; faible : " + ", ".join(f"{nom[i]} {m[i]:.1f}" for i in np.argsort(m)[:4])); print("   produits : " + ", ".join(f"{nom[i]} {pr[i]:.1f}" for i in o[:5]) + " ... " + ", ".join(f"{nom[i]} {pr[i]:.1f}" for i in o[-3:][::-1]))
SANS = {}
for i in range(N): k = np.arange(N) != i; w = C[np.ix_(k, k)]; w = w / np.maximum(w.sum(1, keepdims=True), 1); z = LM(w, X[k])(Y["industrie"][k]); SANS[nom[i]] = float(z["rlag"])
o = sorted(SANS, key=SANS.get); print("   sans une wilaya, influence robuste : " + ", ".join(f"{k} {SANS[k]:.2f}" for k in o[:4]) + " ... " + ", ".join(f"{k} {SANS[k]:.2f}" for k in o[-2:]) + f" ; sous 3,84 : {sum(v < K1 for v in SANS.values())} fois")
