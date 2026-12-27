"""ECO5, chapitre 8 : l'examen. Changer d'examinateur (W), puis éloigner l'élève de ses voisines (validation). NumPy, environ une minute.
   Depuis la racine du dépôt :  python volumes/ECO5/code/08.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(508); NOM = ("régression", "SLX", "SAR", "SEM", "SDM"); KP = np.array([4, 6, 5, 5, 7]); rac = lambda e, a=None: np.sqrt(np.mean(np.square(e), axis=a))

print("1. Six communes sur une route, en trois paires (exemple inventé)"); km = np.array([0, 1, 10, 11, 20, 21.]); y6 = np.array([2, 3, 6, 7, 10, 8.]); PETIT = {}
for t, cache in (("je cache une commune", [[i] for i in range(6)]), ("je cache la paire", [[i - i % 2, i - i % 2 + 1] for i in range(6)])):
    co, mo = [], []
    for i in range(6): s = [j for j in range(6) if j not in cache[i]]; co.append(y6[min(s, key=lambda j: abs(km[j] - km[i]))]); mo.append(y6[s].mean())
    PETIT[t] = (np.array(co), rac(y6 - co), np.array(mo), rac(y6 - mo)); print(f"   {t} : copier la plus proche {np.array(co)}, erreur {rac(y6-co):.2f} ; prendre la moyenne {np.round(mo, 2)}, erreur {rac(y6-mo):.2f}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10])
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}
dist = np.zeros((N, N)) + np.diag([np.inf] * N); route = dist.copy()
for q in lire("algerie/routes_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); dist[i, j] = dist[j, i] = float(q["km_vol"]); route[i, j] = route[j, i] = float(q["km_route"])
def proches(D, k):
    K = np.zeros((N, N))
    for i, o in enumerate(np.argsort(D, axis=1, kind="stable")): K[i, o[:k]] = 1
    return K
C2 = (C + C @ C > 0) * 1.; np.fill_diagonal(C2, 0); FAM = {"Contiguïté": C, "Contiguïté, ordres 1 et 2": C2, **{f"{k} plus proches": proches(dist, k) for k in (3, 4, 5, 6, 8, 10)}, "Seuil de 722 km": (dist <= 722) * 1., "Distance inverse": 1 / dist, "Distance inverse, carré": dist ** -2, "Distance inverse, cube": dist ** -3, "4 plus proches, route": proches(route, 4), "Route inverse, carré": route ** -2}
FAM = {k: B / B.sum(1, keepdims=True) for k, B in FAM.items()}; zone = np.array([q["zone"] for q in T0])

class ATELIER:
    """Estime les cinq modèles sur plusieurs cartes, garde vraisemblance, effet total de la dernière variable et son écart-type."""
    G = np.linspace(-.95, .95, 191)
    KP = np.array([4, 6, 5, 5, 7])                                                                          # nombre de paramètres, variance comprise
    def __init__(s, W, X):
        s.W, s.X, s.XL = W, X, np.column_stack([X, W @ X[:, 1:]]); s.n = len(W); I = np.eye(s.n); om = np.linalg.eigvals(W); s.ld = np.log(np.abs(1 - s.G[:, None] * om)).sum(1); s.A = [W @ np.linalg.inv(I - r * W) for r in s.G]; s.tr = np.array([np.sum(a * a) + np.sum(a * a.T) - 2 * np.trace(a) ** 2 / s.n for a in s.A]); s.BX = [X - r * (W @ X) for r in s.G]; s.PE = [np.linalg.pinv(b) for b in s.BX]; s.T = np.sum(W * W) + np.sum(W * W.T)
    def som(s, L): i = np.clip(L.argmax(0), 1, len(s.G) - 2); j = np.arange(L.shape[1]); a, b, c = L[i - 1, j], L[i, j], L[i + 1, j]; d = np.clip(.5 * (a - c) / np.minimum(a - 2 * b + c, -1e-12), -1, 1); return i, s.G[i] + d * (s.G[1] - s.G[0]), b - .25 * (a - c) * d
    def mco(s, Y, X, a): B = np.linalg.lstsq(X, Y, rcond=None)[0]; S = ((Y - X @ B) ** 2).sum(0); k = X.shape[1]; return dict(L=-s.n / 2 * np.log(S / s.n), t=a @ B, se=np.sqrt(S / (s.n - k) * (a @ np.linalg.inv(X.T @ X) @ a)), c=2.0 if s.n > 100 else 2.017, B=B, r=np.zeros(Y.shape[1]))
    def lag(s, Y, X, a):
        P = np.linalg.pinv(X); M = lambda U: U - X @ (P @ U); e, c = M(Y), M(s.W @ Y); r = s.G[:, None]; i, r, L = s.som(s.ld[:, None] - s.n / 2 * np.log(((e * e).sum(0) - 2 * r * (e * c).sum(0) + r * r * (c * c).sum(0)) / s.n)); B = P @ (Y - r * (s.W @ Y)); F = X @ B; s2 = ((Y - r * (s.W @ Y) - F) ** 2).mean(0); k, K = X.shape[1], Y.shape[1]; H = np.empty_like(F)
        for j in np.unique(i): m = i == j; H[:, m] = s.A[j] @ F[:, m]
        J = np.zeros((K, k + 1, k + 1)); J[:, :k, :k] = (X.T @ X)[None] / s2[:, None, None]; J[:, :k, k] = J[:, k, :k] = (X.T @ H / s2).T; J[:, k, k] = s.tr[i] + (H * H).sum(0) / s2; V = np.linalg.inv(J); t = (a @ B) / (1 - r); g = np.column_stack([a[None] / (1 - r)[:, None], t / (1 - r)]); return dict(L=L, t=t, se=np.sqrt(np.einsum("ki,kij,kj->k", g, V, g)), c=1.96, B=B, r=r)
    def sem(s, Y, a):
        WY = s.W @ Y; S = np.array([((U := Y - r * WY) - b @ (p @ U)).__pow__(2).sum(0) for r, b, p in zip(s.G, s.BX, s.PE)]); i, l, L = s.som(s.ld[:, None] - s.n / 2 * np.log(S / s.n)); B = np.empty((len(a), Y.shape[1])); se = np.empty(Y.shape[1])
        for j in np.unique(i): m = i == j; B[:, m] = s.PE[j] @ (Y[:, m] - s.G[j] * WY[:, m]); se[m] = np.sqrt(S[j, m] / s.n * (a @ np.linalg.inv(s.BX[j].T @ s.BX[j]) @ a))
        if len(l) == 1: b = s.X - l[0] * (s.W @ s.X); B = np.linalg.lstsq(b, Y - l[0] * WY, rcond=None)[0]                  # une seule carte : au sommet exact
        return dict(L=L, t=a @ B, se=se, c=1.96, B=B, r=l)
    def tout(s, Y): a = np.array([0, 0, 1.]); b = np.array([0, 0, 1., 0, 1]); return [s.mco(Y, s.X, a), s.mco(Y, s.XL, b), s.lag(Y, s.X, a), s.sem(Y, a), s.lag(Y, s.XL, b)]
AT = {k: ATELIER(w, X) for k, w in FAM.items()}
def fisher(F, a, b): x = np.linspace(0, 1, 200001)[1:-1]; f = x ** (a / 2 - 1) * (1 - x) ** (b / 2 - 1); s = np.cumsum(f); return 1 - np.interp(a * F / (a * F + b), x, s / s[-1])          # probabilité de dépasser F

print("\n2. Trois études, quatorze matrices, cinq modèles"); SEN = {}; AIC = lambda L: -2 * L + 2 * KP + 2 * KP * (KP + 1) / (N - KP - 1)
for q, y in Y.items():
    T = []
    for k, a in AT.items():
        m = a.tout(y[:, None]); L = np.array([float(z["L"][0]) for z in m]) - N / 2 * (1 + math.log(2 * math.pi)); c = AIC(L); t = np.array([float(z["t"][0]) for z in m]); se = np.array([float(z["se"][0]) for z in m]); p = np.exp(-(c - c.min()) / 2); p /= p.sum(); tm = p @ t; sm = p @ np.sqrt(se ** 2 + (t - tm) ** 2); s0, s1 = (np.exp(-2 / N * m[j]["L"][0]) for j in (0, 1)); F = (s0 - s1) / 2 / (s1 / (N - 5)); T.append(dict(c=c, t=t, se=se, tm=tm, sm=sm, pwx=float(fisher(F, 2, N - 5)), r=float(m[2]["r"][0])))
    cc = np.array([z["c"] for z in T]); w = np.exp(-(cc[:, 1:] - cc.min()) / 2); w0 = math.exp(-(cc[0, 0] - cc.min()) / 2); tt = np.array([z["t"] for z in T]); ss = np.array([z["se"] for z in T]); S = w.sum() + w0; te = ((w * tt[:, 1:]).sum() + w0 * tt[0, 0]) / S; sg = ((w * np.sqrt(ss[:, 1:] ** 2 + (tt[:, 1:] - te) ** 2)).sum() + w0 * math.sqrt(ss[0, 0] ** 2 + (tt[0, 0] - te) ** 2)) / S
    SEN[q] = dict(T=T, w=w / S, te=te, sg=sg); print(f"   {q}\n      {'matrice':<27} vainqueur   AICc du vainqueur  p des voisines  effet total : SLX          SAR          moyenne")
    for k, z in zip(AT, T): print(f"      {k:<27} {NOM[z['c'].argmin()]:<10} {z['c'].min():10.1f} {z['pwx']:18.4f} {z['t'][1]:18.2f} ({z['se'][1]:.2f}) {z['t'][2]:6.2f} ({z['se'][2]:.2f}) {z['tm']:6.2f} ({z['sm']:.2f})")
    print(f"      moyenne des 57 essais : {te:.2f} ({sg:.2f}) ; poids par matrice : " + ", ".join(f"{k} {v:.2f}" for k, v in zip(AT, SEN[q]['w'].sum(1)) if v > .05))

print("\n3. Une fausse W garde ce que les deux W ont en commun"); x = X[:, 2]; COM = {}
for k, w in FAM.items(): G = np.column_stack([un, x, w @ x]); u = np.linalg.lstsq(G, W @ x, rcond=None)[0]; COM[k] = u[1], u[2], np.corrcoef(W @ x, w @ x)[0, 1]
print("   ce que devient un effet des voisines de 1 : " + " ; ".join(f"{k} : {b:.2f} (chez soi {a:+.2f})" for k, (a, b, c) in COM.items()))
y = Y["industrie"]; b0 = np.linalg.lstsq(X, y, rcond=None)[0]; sg0 = math.sqrt(((y - X @ b0) ** 2).mean()); mu = (X @ b0)[:, None]; be = b0[2]; FAUX = {}
for t, (r, th, j) in {"SLX": (0, 1, 1), "SAR": (.5, 0, 2)}.items():
    v = np.linalg.solve(np.eye(N) - r * W, mu + th * (W @ (mu - b0[0])) + sg0 * h.normal(size=(N, 4000))); vrai = be * (1 + th) / (1 - r); LL = []
    for k, a in AT.items(): m = a.mco(v, a.XL, np.array([0, 0, 1., 0, 1])) if j == 1 else a.lag(v, X, np.array([0, 0, 1.])); LL.append(m["L"]); FAUX[t, k] = float(m["t"].mean() / vrai), 100 * float(np.mean(np.abs(m["t"] - vrai) <= m["c"] * m["se"])), float(m["r"].mean())
    LL = np.array(LL); FAUX[t] = 100 * np.mean(LL.argmax(0) == 0); print(f"   vérité {t}, contiguïté : la vraisemblance la retrouve {FAUX[t]:.0f} fois sur 100\n      " + "\n      ".join(f"{k:<27} effet total moyen / vrai {FAUX[t, k][0]:.2f} ; intervalle juste {FAUX[t, k][1]:.0f} %" + (f" ; rho moyen {FAUX[t, k][2]:.2f}" if j == 2 else "") for k in AT))


# La validation : on cache la wilaya i, et peut-être d'autres. On estime sur le reste, puis on prédit i avec tout ce qui reste visible.
o1 = C > 0; o2 = o1 | ((C @ C) > 0); CACHE = {"elle seule": np.eye(N, dtype=bool), "et ses voisines": np.eye(N, dtype=bool) | o1, "et les voisines des voisines": np.eye(N, dtype=bool) | o2, "et toute sa zone": zone[:, None] == zone[None]}
class EXAMEN:
    """Prédit chaque wilaya cachée. Vraisemblance exacte des wilayas visibles ; X est connue partout."""
    def __init__(s, W, X, pas=.025): s.W, s.X, s.XL, s.n = W, X, np.column_stack([X, W @ X[:, 1:]]), len(W); s.G = np.arange(-.9, .9001, pas); I = np.eye(s.n); s.A = [np.linalg.inv(I - r * W) for r in s.G]; s.O = [a @ a.T for a in s.A]
    def lin(s, Y, X, cache): P = np.empty_like(Y); [P.__setitem__(i, X[i] @ np.linalg.lstsq(X[~c], Y[~c], rcond=None)[0]) for i, c in enumerate(cache)]; return P
    def spa(s, Y, nom, cache):
        X = s.XL if nom == "SDM" else s.X; P = np.empty_like(Y); vus = {}
        for i, c in enumerate(cache):
            v = np.flatnonzero(~c); cle = c.tobytes()
            if cle not in vus:                                                                               # mêmes wilayas visibles : même estimation
                b = np.full(Y.shape[1], -np.inf); vus[cle] = R = np.empty((s.n, Y.shape[1]))
                for a, O in zip(s.A, s.O):
                    M = X if nom == "SEM" else a @ X; L = np.linalg.cholesky(O[np.ix_(v, v)]); Li = np.linalg.inv(L); Ms, Ys = Li @ M[v], Li @ Y[v]; B = np.linalg.lstsq(Ms, Ys, rcond=None)[0]; U = Ys - Ms @ B; l = -len(v) / 2 * np.log((U * U).sum(0)) - np.log(np.diag(L)).sum(); k = l > b
                    if k.any(): R[:, k] = M @ B[:, k] + O[:, v] @ (Li.T @ U[:, k]); b = np.maximum(b, l)
            P[i] = vus[cle][i]
        return P
    def copie(s, Y, cache): P = np.empty_like(Y); [P.__setitem__(i, Y[np.array([j for j in np.argsort(dist[i], kind="stable") if not c[j]][:4])].mean(0)) for i, c in enumerate(cache)]; return P
    def moyenne(s, Y, cache): return np.array([Y[~c].mean(0) for c in cache])
    def tout(s, Y, cache): return {"moyenne": s.moyenne(Y, cache), "copie de 4": s.copie(Y, cache), "régression": s.lin(Y, s.X, cache), "SLX": s.lin(Y, s.XL, cache), **{k: s.spa(Y, k, cache) for k in ("SAR", "SEM", "SDM")}}

print("\n4. Trois études, quatre examens : erreur moyenne de prévision (racine du carré moyen, en logarithmes)"); EX = EXAMEN(W, X, .005); VAL = {}
YY = np.column_stack(list(Y.values()))
for e, c in CACHE.items():
    P = EX.tout(YY, c); print(f"   cachée : {e} ({c.sum(1).mean():.1f} wilayas en moyenne)")
    for j, q in enumerate(Y): VAL[q, e] = {k: YY[:, j] - p[:, j] for k, p in P.items()}; print(f"      {q:<10} " + ", ".join(f"{k} {rac(v):.3f}" for k, v in VAL[q, e].items()))
print("   L'avance est-elle nette ? Gain sur la régression, en erreur carrée moyenne, et son écart-type entre wilayas"); GAIN = {}
for q in Y:
    for e in CACHE:
        z = VAL[q, e]; o = {}
        for k in ("SLX", "SAR", "SEM", "SDM"): d = z["régression"] ** 2 - z[k] ** 2; o[k] = d.mean(), d.std(ddof=1) / math.sqrt(N), int((d > 0).sum())
        GAIN[q, e] = o; print(f"      {q:<10} {e:<29} : " + ", ".join(f"{k} {a:+.3f} ({b:.3f}), mieux pour {c} wilayas" for k, (a, b, c) in o.items()))
print("   Où se trompe-t-on le plus ? (SLX pour les PME, SAR pour l'industrie, régression pour l'eau ; elle seule cachée)")
for q, k in (("PME", "SLX"), ("industrie", "SAR"), ("eau", "régression")): v = VAL[q, "elle seule"][k]; o = np.argsort(-np.abs(v))[:5]; print(f"      {q:<10} " + ", ".join(f"{nom[i]} {v[i]:+.2f} (facteur {math.exp(v[i]):.2f})" for i in o) + f" ; part du carré total : {100*(v[o]**2).sum()/(v**2).sum():.0f} %")
print("   La même note avec les autres matrices (elle seule cachée)"); VW = {}
for k, w in FAM.items(): z = EXAMEN(w, X, .02); a, b = z.lin(YY, z.XL, CACHE["elle seule"]), z.spa(YY, "SAR", CACHE["elle seule"]); VW[k] = rac(YY - a, 0), rac(YY - b, 0); print(f"      {k:<27} SLX " + " ".join(f"{v:.3f}" for v in VW[k][0]) + " ; SAR " + " ".join(f"{v:.3f}" for v in VW[k][1]))

print("   Pourquoi le seuil de 722 km échoue : levier h de chaque wilaya dans le SLX"); LEV = {}
for k in ("Contiguïté", "Seuil de 722 km"):
    Z = np.column_stack([X, FAM[k] @ X[:, 1:]]); H = Z @ np.linalg.pinv(Z); g = np.diag(H); o = np.argsort(-g)[:3]; e = {q: ((y - H @ y) / (1 - g)) for q, y in Y.items()}; LEV[k] = g, e, [(b[-2:], b) for b in (np.linalg.lstsq(Z[np.arange(N) != i], Y["eau"][np.arange(N) != i], rcond=None)[0] for i in [*o, N])]; t = [b[2] + b[4] for _, b in LEV[k][2]]
    print(f"      {k:<16} : " + ", ".join(f"{nom[i]} h = {g[i]:.2f}, erreur eau {e['eau'][i]:+.2f}, part du carré {100*e['eau'][i]**2/(e['eau']@e['eau']):.0f} %, effet total sans elle {u:.2f}" for i, u in zip(o, t)) + f" ; avec toutes {t[-1]:.2f}")

print("\n5. Que mesure chaque examen ? Données simulées, contiguïté"); K = 400; E5 = EXAMEN(W, X, .05); SIM = {}; I = np.eye(N)
for t, (l, r) in {"SEM, force 0,7": (.7, 0), "SAR, force 0,5": (0, .5)}.items():
    f = lambda: np.linalg.solve(I - r * W, mu + np.linalg.solve(I - l * W, sg0 * h.normal(size=(N, K)))); u, v = f(), f(); o = {}
    for e, c in CACHE.items(): o[e] = {k: float(rac(u - p)) for k, p in E5.tout(u, c).items()}
    vide = [np.zeros(N, bool)]; B = np.linalg.lstsq(X, u, rcond=None)[0]; BL = np.linalg.lstsq(E5.XL, u, rcond=None)[0]; ne = {"moyenne": np.tile(u.mean(0), (N, 1)), "régression": X @ B, "SLX": E5.XL @ BL}
    for k in ("SAR", "SEM", "SDM"):                                                                         # un pays neuf : mêmes X, chocs neufs, aucune voisine connue
        XX = E5.XL if k == "SDM" else X; b = np.full(K, -np.inf); R = np.empty((N, K))
        for a, O in zip(E5.A, E5.O): M = XX if k == "SEM" else a @ XX; Li = np.linalg.inv(np.linalg.cholesky(O)); B = np.linalg.lstsq(Li @ M, Li @ u, rcond=None)[0]; U = Li @ (u - M @ B); q = -N / 2 * np.log((U * U).sum(0)) + np.log(np.diag(Li)).sum(); g = q > b; R[:, g] = M @ B[:, g]; b = np.maximum(b, q)
        ne[k] = R
    o["pays neuf (vérité)"] = {k: float(rac(v - p)) for k, p in ne.items()}; SIM[t] = o; print(f"   vérité {t}")
    for e, z in o.items(): print(f"      {e:<29} " + ", ".join(f"{k} {x:.2f}" for k, x in z.items()))

print("\n6. Une variable inutile, mais en taches : quel examen la garde ?"); GAR = {}; K = 3000
for l in (0, .7, .9):
    n_ = {k: 0 for k in ("AICc", *CACHE)}; g3 = {c: [np.flatnonzero(~z) for z in m] for c, m in CACHE.items()}
    for _ in range(K):
        z = np.linalg.solve(I - .9 * W, h.normal(size=N)); u = mu[:, 0] + np.linalg.solve(I - l * W, sg0 * h.normal(size=N)); X3 = np.column_stack([X, (z - z.mean()) / z.std()]); H0, H1 = X @ np.linalg.pinv(X), X3 @ np.linalg.pinv(X3); e0, e1 = u - H0 @ u, u - H1 @ u; ai = lambda e, k: N * np.log(e @ e) + 2 * k + 2 * k * (k + 1) / (N - k - 1); n_["AICc"] += ai(e1, 5) < ai(e0, 4)
        for c, m in CACHE.items():                                                                           # raccourci : on n'estime qu'une fois, avec la matrice chapeau
            if c == "elle seule": a, b = e0 / (1 - np.diag(H0)), e1 / (1 - np.diag(H1))
            else: a, b = (np.array([np.linalg.solve(np.eye(q.sum()) - H[np.ix_(q, q)], e[q])[np.flatnonzero(q).searchsorted(i)] for i, q in enumerate(m)]) for H, e in ((H0, e0), (H1, e1)))
            n_[c] += b @ b < a @ a
    GAR[l] = {k: 100 * v / K for k, v in n_.items()}; print(f"   force des erreurs {l} : gardée " + ", ".join(f"{k} {v:.0f} %" for k, v in GAR[l].items()))
