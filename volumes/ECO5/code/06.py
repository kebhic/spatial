"""ECO5, chapitre 6 : des thermomètres inégaux et des jumeaux. Tests d'hétéroscédasticité, multicolinéarité entre X et WX. NumPy et SciPy, environ une minute.
   Depuis la racine du dépôt :  python volumes/ECO5/code/06.py"""
import csv, math
import numpy as np
from scipy.stats import chi2, t as student
D = "donnees/"; h = np.random.default_rng(506)

def tests(E, Z):
    """Breusch-Pagan et Koenker : les carrés des résidus E (une carte par colonne) dépendent-ils de Z ?"""
    n = len(Z); Z = np.column_stack([np.ones(n), Z]); g = E * E / (E * E).mean(0); f = Z @ (np.linalg.pinv(Z) @ g); sce = ((f - 1) ** 2).sum(0); return sce / 2, n * sce / ((g - 1) ** 2).sum(0), Z.shape[1] - 1

print("1. À la main (exemples inventés)"); e4 = np.array([1., -1, 3, -3]); MAIN = tests(e4[:, None], np.array([0., 0, 1, 1])); print(f"   résidus (1, -1, 3, -3), deux petites communes : Breusch-Pagan {MAIN[0][0]:.2f}, Koenker {MAIN[1][0]:.2f}")
JUM = {r: (1 / (1 - r * r), 2 / (1 + r), 2 / (1 - r)) for r in (0, .5, .9, .99)}
for r, v in JUM.items(): print(f"   jumeaux, corrélation {r:<4} : variance d'une pente {v[0]:.2f}, de la somme {v[1]:.2f}, de la différence {v[2]:.1f}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10]); XL = np.column_stack([X, W @ X[:, 1:]])
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}

P = lambda X: np.linalg.pinv(X); RES = lambda X, Y: Y - X @ (P(X) @ Y); lp = np.log(pop); lat = par_code(lire("algerie/points_48.csv"), "lat_centre"); q1, q2 = X[:, 1] - X[:, 1].mean(), X[:, 2] - X[:, 2].mean(); ZS = {"population (log)": lp, "les deux variables": X[:, 1:], "White (carrés, produit)": np.column_stack([q1, q2, q1 ** 2, q2 ** 2, q1 * q2]), "latitude": lat}

print("\n2. Trois études, modèle avec les voisines : les chocs ont-ils la même taille ? Probabilités du khi-deux, puis simulées"); HET = {}; SIM = {}
for m, x in (("deux variables", X), ("et leurs voisines", XL)):
    U = RES(x, h.normal(size=(N, 20000)))
    for z, Z in ZS.items(): SIM[m, z] = tests(U, Z)
    for q, y in Y.items():
        e = RES(x, y); o = []
        for z, Z in ZS.items(): b, k, d = tests(e[:, None], Z); HET[q, m, z] = v = (float(b[0]), float(k[0]), float(chi2.sf(b[0], d)), float(chi2.sf(k[0], d)), float((SIM[m, z][0] >= b[0]).mean()), float((SIM[m, z][1] >= k[0]).mean())); o.append(f"{z} : BP {v[0]:.1f} ({v[2]:.3f}, {v[4]:.3f}), Koenker {v[1]:.1f} ({v[3]:.3f}, {v[5]:.3f})")
        print(f"   {q:<10} {m:<18} " + " ; ".join(o))
i = np.argsort(pop)[:24]; RAP = {}
for q, y in Y.items(): e = RES(XL, y); j = np.setdiff1d(np.arange(N), i); RAP[q] = (e[i] ** 2).mean() / (e[j] ** 2).mean(), np.corrcoef(lp, e * e)[0, 1]; print(f"   {q:<10} variance des 24 petites / 24 grandes : {RAP[q][0]:.1f} ; corrélation entre population (log) et carré du résidu {RAP[q][1]:.2f}")

print("\n3. Que valent les tests ? Part des cartes où p < 5 %, 20 000 cartes, modèle avec les deux variables"); K = 20000; S = lambda r, u: np.linalg.solve(np.eye(N) - r * W, u); pt = 1 / np.sqrt(pop / pop.mean()); pt2 = pt / math.sqrt((pt ** 2).mean()); G = np.argsort(lat)[:12]; sud = np.ones(N); sud[G] = 2
LOI = {"normaux, même taille": lambda: h.normal(size=(N, K)), "loi très irrégulière": lambda: h.standard_t(4, size=(N, K)), "erreurs dépendantes, 0,5": lambda: S(.5, h.normal(size=(N, K))), "erreurs dépendantes, 0,8": lambda: S(.8, h.normal(size=(N, K))), "petites wilayas plus agitées": lambda: h.normal(size=(N, K)) * pt[:, None], "quart sud, 2 fois plus agité": lambda: h.normal(size=(N, K)) * sud[:, None]}; VAL = {}
def moran(E, x): e = E / np.sqrt((E * E).sum(0)); return (e * (W @ e)).sum(0)
seuil = np.quantile(moran(RES(X, h.normal(size=(N, 50000))), X), .95)
for n, g in LOI.items():
    E = RES(X, g()); a, b = tests(E, lp), tests(E, lat); VAL[n] = [100 * np.mean(v) for v in (a[0] > 3.841, a[1] > 3.841, b[1] > 3.841, moran(E, X) > seuil)]; print(f"   {n:<32} population : BP {VAL[n][0]:4.1f} %, Koenker {VAL[n][1]:4.1f} % ; latitude : Koenker {VAL[n][2]:4.1f} % ; Moran {VAL[n][3]:4.1f} %")

print("\n4. Les jumeaux : x et la moyenne des voisines"); VIF = lambda X, j: 1 / (1 - (lambda x, Z: 1 - (RES(Z, x) ** 2).sum() / ((x - x.mean()) ** 2).sum())(X[:, j], np.delete(X, j, 1))); JX = {}
for n, x in (("urbanisation", X[:, 1]), ("analphabétisme", X[:, 2])): c = x - x.mean(); w = W @ x; I = c @ W @ c / (c @ c); r = np.corrcoef(x, w)[0, 1]; JX[n] = I, r, x.std() / w.std(), 1 / (1 - r * r); print(f"   {n:<15} Moran {I:.2f} ; corrélation avec les voisines {r:.2f} ; à elle seule, elle donne un facteur {JX[n][3]:.1f}")
FAC = [VIF(XL, j) for j in range(1, 5)]; FX = [VIF(X, j) for j in (1, 2)]; Zn = XL / np.sqrt((XL ** 2).sum(0)); sv = np.linalg.svd(Zn, compute_uv=False); KAP = sv[0] / sv[-1]; Zc = XL[:, 1:] - XL[:, 1:].mean(0); Zc = Zc / np.sqrt((Zc ** 2).sum(0)); sc = np.linalg.svd(Zc, compute_uv=False); KAC = sc[0] / sc[-1]; print("   facteurs d'inflation : régression " + ", ".join(f"{v:.1f}" for v in FX) + " ; SLX (urb., anal., urb. voisines, anal. voisines) " + ", ".join(f"{v:.1f}" for v in FAC) + f" ; indice de conditionnement {KAP:.0f}, et {KAC:.1f} une fois les variables centrées")
ETU = {}
for q, y in Y.items():
    e = RES(XL, y); s2 = e @ e / (N - 5); V = s2 * np.linalg.inv(XL.T @ XL); b = P(XL) @ y; sd = np.sqrt(np.diag(V)); a = np.array([0, 0, 1, 0, 1.]); d_ = np.array([0, 0, 1, 0, -1.]); H = np.einsum("ij,ij->i", XL @ np.linalg.inv(XL.T @ XL), XL); A = P(XL); HC = (A * (e / (1 - H)) ** 2) @ A.T; ETU[q] = o = dict(b=b[2], th=b[4], sb=sd[2], st=sd[4], tot=a @ b, sT=math.sqrt(a @ V @ a), sd=math.sqrt(d_ @ V @ d_), cor=V[2, 4] / sd[2] / sd[4], hT=math.sqrt(a @ HC @ a), hb=math.sqrt(HC[2, 2]), ht=math.sqrt(HC[4, 4]), V=V[np.ix_([2, 4], [2, 4])])
    print(f"   {q:<10} chez soi {o['b']:.2f} ({o['sb']:.2f}), voisines {o['th']:.2f} ({o['st']:.2f}), total {o['tot']:.2f} ({o['sT']:.2f}), différence ({o['sd']:.2f}) ; corrélation des deux pentes {o['cor']:.2f} ; marges robustes HC3 : {o['hb']:.2f}, {o['ht']:.2f}, total {o['hT']:.2f}")

print("\n5. Plus la variable est lisse sur la carte, plus les jumeaux se ressemblent (une variable et sa moyenne voisine, 4 000 tirages)"); LIS = {}
for l in (0, .3, .5, .7, .9, .95):
    x = S(l, h.normal(size=(N, 4000))); x = x - x.mean(0); w = W @ x; w = w - w.mean(0); a, b, c = (x * x).sum(0), (w * w).sum(0), (x * w).sum(0); de = a * b - c * c; r = c / np.sqrt(a * b); sx = np.sqrt(a / N); LIS[l] = [np.median(v) for v in (c / a, r, 1 / (1 - r * r), np.sqrt(b / de) * sx, np.sqrt(a / de) * sx, np.sqrt((a + b - 2 * c) / de) * sx)]; v = LIS[l]; print(f"   lissage {l:<4} : Moran {v[0]:.2f} ; corrélation {v[1]:.2f} ; facteur {v[2]:.1f} ; écart-type chez soi {v[3]:.2f}, voisines {v[4]:.2f}, total {v[5]:.2f}")

print("\n6. Remplir la valise : p variables lisses (0,7) et leurs voisines, 48 wilayas, 1 000 tirages"); VAR = {}
for p in (1, 2, 4, 6, 8, 10):
    o = []
    for _ in range(1000):
        x = S(.7, h.normal(size=(N, p))); x = (x - x.mean(0)) / x.std(0); Z = np.column_stack([un, x, W @ x]); Q = np.linalg.inv(Z.T @ Z); a = np.zeros(2 * p + 1); a[1] = a[1 + p] = 1; w = W @ x[:, 0]; o.append((Q[1 + p, 1 + p] * N * w.var(), math.sqrt(Q[1, 1]), math.sqrt(Q[1 + p, 1 + p]), math.sqrt(a @ Q @ a)))
    VAR[p] = v = np.median(o, 0) ; print(f"   {p:>2} variables, {2*p+1:>2} pentes : facteur des voisines {v[0]:.1f} ; écarts-types : chez soi {v[1]:.2f}, voisines {v[2]:.2f}, total {v[3]:.2f} (pour un choc d'écart-type 1)")

print("\n7. Retirer un jumeau : vrai modèle avec les voisines, effets de l'industrie ; 20 000 cartes"); y = Y["industrie"]; b = P(XL) @ y; s = math.sqrt((RES(XL, y) ** 2).sum() / (N - 5)); K = 20000; vrai = b[2] + b[4]; a = np.array([0, 0, 1, 0, 1.]); RET = {}; tq = student.ppf(.975, N - 5), student.ppf(.975, N - 3)
for n, f in (("même taille", un), ("petites wilayas plus agitées", pt2)):
    U = (XL @ b)[:, None] + s * h.normal(size=(N, K)) * f[:, None]; B = P(XL) @ U; e = U - XL @ B; iX = np.linalg.inv(XL.T @ XL); v = (e * e).sum(0) / (N - 5); T = a @ B; se = np.sqrt(v * (a @ iX @ a)); H = np.einsum("ij,ij->i", XL @ iX, XL); c = a @ P(XL); hc = np.sqrt((c[:, None] ** 2 * (e / (1 - H)[:, None]) ** 2).sum(0)); tt = np.abs(B[4]) / np.sqrt(v * iX[4, 4]); Bp = P(X) @ U; ep = U - X @ Bp; sp = np.sqrt((ep * ep).sum(0) / (N - 3) * np.linalg.inv(X.T @ X)[2, 2]); ret = tt < tq[0]
    RET[n] = r = [100 * np.mean(~ret), 100 * np.mean(np.abs(T - vrai) < tq[0] * se), 100 * np.mean(np.abs(T - vrai) < tq[0] * hc), 100 * np.mean(np.abs(Bp[2] - vrai) < tq[1] * sp), 100 * np.mean(np.where(ret, np.abs(Bp[2] - vrai) < tq[1] * sp, np.abs(T - vrai) < tq[0] * se)), T.std(), Bp[2].mean()]
    print(f"   {n:<30} effet total vrai {vrai:.2f} ; la pente des voisines sort dans {r[0]:.0f} % des cartes ; intervalles justes : ordinaire {r[1]:.0f} %, HC3 {r[2]:.0f} % ; si l'on retire les voisines {r[3]:.0f} % (centré sur {r[6]:.2f}) ; si on les retire quand elles ne sortent pas {r[4]:.0f} %")

print("\n8. Les plus grandes surprises"); CAR = {}
for q, y in Y.items(): e = RES(XL, y); e = e / math.sqrt((e * e).mean()); CAR[q] = e; o = np.argsort(-np.abs(e)); print(f"   {q:<10} " + ", ".join(f"{nom[i]} {e[i]:.1f} (rang de population {int((pop > pop[i]).sum()) + 1})" for i in o[:6]))

print("\n9. Le troisième jumeau : Wy et les voisines dans le SDM"); om = np.linalg.eigvals(W); GR = np.linspace(-.95, .95, 1901); ld = np.log(np.abs(1 - GR[:, None] * om)).sum(1); TRI = {}
for q, y in Y.items():
    e, c = RES(XL, y), RES(XL, W @ y); r = GR[np.argmax(ld - N / 2 * np.log(e @ e - 2 * GR * (e @ c) + GR ** 2 * (c @ c)))]; u = y - r * (W @ y); b = P(XL) @ u; s2 = ((u - XL @ b) ** 2).mean(); A = W @ np.linalg.inv(np.eye(N) - r * W); H = A @ (XL @ b); J = np.zeros((6, 6)); J[:5, :5] = XL.T @ XL / s2; J[:5, 5] = J[5, :5] = XL.T @ H / s2; J[5, 5] = np.sum(A * A) + np.sum(A * A.T) - 2 * np.trace(A) ** 2 / N + H @ H / s2; V = np.linalg.inv(J); sd = np.sqrt(np.diag(V)); TRI[q] = float(r), sd[5], b[4], sd[4], V[4, 5] / sd[4] / sd[5], ETU[q]["st"]; v = TRI[q]; print(f"   {q:<10} rho {v[0]:.2f} ({v[1]:.2f}), voisines {v[2]:.2f} ({v[3]:.2f}, contre {v[5]:.2f} dans le SLX) ; corrélation entre rho et la pente des voisines {v[4]:.2f}")

print("\n10. Le test de Koenker sur la population tient-il à une seule wilaya ? Une wilaya retirée, W recalculée"); UNE = {}
for q in ("PME", "eau"):
    o = {}
    for i in range(N): k = np.arange(N) != i; w = C[np.ix_(k, k)]; w = w / np.maximum(w.sum(1, keepdims=True), 1); Z = np.column_stack([X[k], w @ X[k][:, 1:]]); o[nom[i]] = float(chi2.sf(tests(RES(Z, Y[q][k])[:, None], lp[k])[1][0], 1))
    UNE[q] = o; t = sorted(o, key=o.get); print(f"   {q:<10} probabilité de {o[t[0]]:.3f} (sans {t[0]}) à {o[t[-1]]:.3f} (sans {t[-1]}), puis {o[t[-2]]:.3f} (sans {t[-2]}) ; au-dessus de 5 % : {sum(v > .05 for v in o.values())} fois")
DEM = {}
for q in ("PME", "eau"):
    e = RES(XL, Y[q]); o = np.argsort(pop); DEM[q] = []
    for ex in ((), ("Illizi",), ("Illizi", "Tipaza")): k = [j for j in o if nom[j] not in ex]; m = len(k) // 2; DEM[q].append((e[k[:m]] ** 2).mean() / (e[k[m:]] ** 2).mean())
    i = nom.index("Illizi"); k = np.arange(N) != i; w = C[np.ix_(k, k)]; w = w / w.sum(1, keepdims=True); a, c = RES(X[k], Y[q][k]), RES(X[k], w @ Y[q][k]); l = np.log(np.abs(1 - GR[:, None] * np.linalg.eigvals(w))).sum(1); r = GR[np.argmax(l - 47 / 2 * np.log(a @ a - 2 * GR * (a @ c) + GR ** 2 * (c @ c)))]; DEM[q].append(float(chi2.sf(tests((a - r * c)[:, None], lp[k])[1][0], 1))); print(f"   {q:<10} variance de la moitié la moins peuplée / l'autre : {DEM[q][0]:.1f} ; sans Illizi {DEM[q][1]:.1f} ; sans Illizi ni Tipaza {DEM[q][2]:.1f} ; test de Koenker sur les erreurs du SAR, sans Illizi : p = {DEM[q][3]:.2f}")
