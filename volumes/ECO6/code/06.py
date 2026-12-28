"""ECO6, chapitre 6 : le parfum et le rhume. Débordements locaux et globaux. NumPy, moins d'une minute.
   Depuis la racine du dépôt :  python volumes/ECO6/code/06.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(606); np.set_printoptions(precision=3, suppress=True); inv = np.linalg.inv

print("1. Trois communes A - B - C : même total, deux cartes (exemple inventé)"); W3 = np.array([[0, 1, 0], [.5, 0, .5], [0, 1, 0]]); I3 = np.eye(3); LOC = 6 * I3 + 6 * W3; GLO = 6 * inv(I3 - .5 * W3)
for n, S in (("local : beta = 6, theta = 6", LOC), ("global : beta = 6, rho = 0,5", GLO)): print(f"   {n} ; A change : {S[:, 0]}, somme {S[:, 0].sum():.0f} ; ligne de A : {S[0]}, somme {S[0].sum():.0f}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10]); XL = np.column_stack([X, W @ X[:, 1:]])
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}
I = np.eye(N); 
def estime(y, m, W=W, X=X):
    """Maximum de vraisemblance. Rend rho (ou lambda), les pentes chez soi, celles des voisines, et le tableau des effets de chaque variable."""
    n, q = len(y), X.shape[1] - 1; Z = np.column_stack([X, W @ X[:, 1:]]) if m in ("SLX", "SDM") else X; J = np.eye(n)
    def L(r, tout=False): A = J - r * W; F = A @ Z if m == "SEM" else Z; b = np.linalg.lstsq(F, A @ y, rcond=None)[0]; s2 = ((A @ y - F @ b) ** 2).mean(); return (b, s2) if tout else np.linalg.slogdet(A)[1] - n / 2 * math.log(s2)
    r = 0.
    if m in ("SAR", "SEM", "SDM"):
        a, c = -.95, .95
        for _ in range(12): g = np.linspace(a, c, 21); k = int(np.argmax([L(v) for v in g])); a, c = g[max(k - 1, 0)], g[min(k + 1, 20)]
        r = (a + c) / 2
    b, s2 = L(r, True); t = b[q + 1:] if len(b) > q + 1 else np.zeros(q); V = np.linalg.inv(J - r * W) if m in ("SAR", "SDM") else J; return dict(r=r, b=b[1:q + 1], t=t, s2=s2, b0=b[0], V=V, S=[V @ (b[j + 1] * J + t[j] * W) for j in range(q)])
def trois(S): n = len(S); d = np.trace(S) / n; t = S.sum() / n; return d, t - d, t
dist = np.zeros((N, N)) + np.diag([np.inf] * N); route = dist.copy()
for q in lire("algerie/routes_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); dist[i, j] = dist[j, i] = float(q["km_vol"]); route[i, j] = route[j, i] = float(q["km_route"])
def proches(D, k):
    K = np.zeros((N, N))
    for i, o in enumerate(np.argsort(D, axis=1, kind="stable")): K[i, o[:k]] = 1
    return K
s = C.sum(1); FAM = {"Contiguïté": C, "Distance inverse, carré": dist ** -2.}; FAM = {k: B / B.sum(1, keepdims=True) for k, B in FAM.items()}
O = np.full((N, N), 99); np.fill_diagonal(O, 0); A = I.copy()
for k in range(1, 12): A = (A @ (C + I) > 0) * 1.; O[(A > 0) & (O == 99)] = k
km = np.where(np.isinf(dist), 0, dist)
def cercles(S): return np.array([100 * S[O == k].sum() / S.sum() for k in range(3)] + [100 * S[O >= 3].sum() / S.sum()])
def portee(S): z = np.abs(S) * ~np.eye(N, dtype=bool); return (z * km).sum() / z.sum()
def table(S, p=.9):
    """Combien de wilayas faut-il réunir pour couvrir la part p de l'effet d'une wilaya, elle comprise ?"""
    a = -np.sort(-np.abs(S), axis=0); return (a.cumsum(0) < p * a.sum(0) - 1e-12).sum(0) + 1

print("2. L'industrie, 10 points d'analphabétisme : où va l'effet ?"); y = Y["industrie"]; E = {m: estime(y, m) for m in ("SLX", "SAR", "SDM")}; SS = {m: e["S"][1] for m, e in E.items()}
for m, S in SS.items(): t = trois(S); c = cercles(S); T = table(S); print(f"   {m} : direct {t[0]:.2f}, indirect {t[1]:.2f}, total {t[2]:.2f} ; chez soi, 1 pas, 2 pas, plus : {c.round(0)} % ; distance moyenne de l'indirect {portee(S):.0f} km ; wilayas touchées par Djelfa {(abs(S[:, nom.index('Djelfa')]) > 1e-12).sum()}")

print("\n3. La table de réunion : wilayas à réunir pour couvrir 90 % de l'effet"); TAB = {m: table(S) for m, S in SS.items()}
for m, T in TAB.items(): o = np.argsort(-T, kind="stable"); print(f"   {m} : moyenne {T.mean():.1f}, de {T.min()} ({', '.join(nom[i] for i in np.flatnonzero(T == T.min()))}) à {T.max()} ({', '.join(nom[i] for i in np.flatnonzero(T == T.max()))}) ; Djelfa {T[nom.index('Djelfa')]}, Alger {T[nom.index('Alger')]}, Laghouat {T[nom.index('Laghouat')]}")
RHO = {}
for r in (.2, .4, .524, .6, .8, .9): T = table(inv(I - r * W)); RHO[r] = T.mean(), T.min(), T.max(); print(f"   écho {r} : {T.mean():.1f} en moyenne, de {T.min()} à {T.max()}")

print("\n4. Local ne veut pas dire proche"); PROX = {}
for k, w_ in FAM.items():
    for m in ("SLX", "SAR"): z = estime(y, m, W=w_, X=X); S = z["S"][1]; T = table(S); PROX[k, m] = trois(S), portee(S), (abs(S[:, nom.index("Djelfa")]) > 1e-9).sum() - 1, T.mean(), z["r"]; print(f"   {k:<24} {m} : indirect {PROX[k, m][0][1]:.2f} ; {PROX[k, m][2]} autres wilayas touchées par Djelfa ; distance moyenne {PROX[k, m][1]:.0f} km ; table de {T.mean():.0f}" + (f" ; rho {z['r']:.2f}" if m == "SAR" else ""))

GR = np.linspace(-.9, .97, 188); LD = np.log(1 - np.outer(GR, om := np.linalg.eigvals(W).real)).sum(1); AA = [I - r * W for r in GR]
def proj(Z): return Z @ np.linalg.pinv(Z)
PJ = {"SLX": proj(XL), "SAR": proj(X), "SDM": proj(XL)}; PE = [proj(a @ XL) for a in AA]
def vrais(Y_, m):
    """Log-vraisemblance maximale. Y_ : wilayas x copies x essais ; les copies partagent les mêmes paramètres."""
    k = Y_.shape[1]; n = N * k; bar = Y_.mean(1); q = lambda M_, u: np.einsum("ir,ij,jr->r", u, M_, u, optimize=True)
    if m == "SLX": return -n / 2 * np.log((Y_ ** 2).sum((0, 1)) - k * q(PJ[m], bar))
    WY = np.einsum("ij,jkr->ikr", W, Y_); a, b_, c = (Y_ ** 2).sum((0, 1)), (Y_ * WY).sum((0, 1)), (WY ** 2).sum((0, 1)); out = np.full(a.shape, -np.inf)
    for r, ld, a_, pe in zip(GR, LD, AA, PE): u = a_ @ bar; out = np.maximum(out, k * ld - n / 2 * np.log(a - 2 * r * b_ + r * r * c - k * q(pe if m == "SDEM" else PJ[m], u)))
    return out
print("\n5. Les données savent-elles choisir ? Écart de vraisemblance pénalisée (AIC/2), global moins local ; le SLX a un paramètre de plus que le SAR"); DUEL = {}
for q, y_ in Y.items(): z = y_[:, None, None]; L = {m: vrais(z, m)[0] for m in ("SLX", "SAR", "SDM", "SDEM")}; DUEL[q] = L["SAR"] - L["SLX"] + 1, L["SDM"] - L["SDEM"]; print(f"   {q:<10} SAR - SLX : {DUEL[q][0]:+.2f} ; SDM - SDEM : {DUEL[q][1]:+.2f}")

print("\n6. Combien de cartes pour choisir ? Mêmes variables, chocs nouveaux, 2 000 essais par case, valeurs de l'industrie"); es, el = E["SAR"], E["SLX"]; R = 2000; CHOIX = {}
def sdem(y_):
    L = []
    for r, ld, a_ in zip(GR, LD, AA): F = a_ @ XL; u = a_ @ y_; L.append(ld - N / 2 * math.log(((u - proj(F) @ u) ** 2).sum()))
    k = int(np.argmax(L)); a_ = AA[k]; c = np.linalg.lstsq(a_ @ XL, a_ @ y_, rcond=None)[0]; return GR[k], c, ((a_ @ (y_ - XL @ c)) ** 2).mean()
lam, cd, vd = sdem(y); print(f"   SDEM de l'industrie : lambda {lam:.2f}, beta {cd[2]:.2f}, theta {cd[4]:.2f}, total {cd[2]+cd[4]:.2f}"); ed = E["SDM"]
def bruit(k, v): return math.sqrt(v) * h.normal(size=(N, k, R))
MONDE = {"SAR": (es["V"] @ X @ np.r_[es["b0"], es["b"]], es["V"], es["s2"]), "SLX": (XL @ np.r_[el["b0"], el["b"], el["t"]], I, el["s2"]), "SDM": (ed["V"] @ XL @ np.r_[ed["b0"], ed["b"], ed["t"]], ed["V"], ed["s2"]), "SDEM": (XL @ cd, inv(I - lam * W), vd)}
for a, b_ in (("SAR", "SLX"), ("SDM", "SDEM")):
    for k in (1, 2, 5, 10, 20):
        p = []
        for vrai in (a, b_): mu, V_, v = MONDE[vrai]; z = mu[:, None, None] + np.einsum("ij,jkr->ikr", V_, bruit(k, v)); d = vrais(z, a) - vrais(z, b_) + (a == "SAR"); p.append(100 * ((d > 0) == (vrai == a)).mean())
        CHOIX[a, k] = p; print(f"   {k:>2} copies de la carte : {a} vrai, reconnu {p[0]:.0f} % ; {b_} vrai, reconnu {p[1]:.0f} %")
