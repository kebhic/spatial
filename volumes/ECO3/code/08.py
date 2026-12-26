"""ECO3, chapitre 8 : le SAC, décalage et erreurs ensemble. NumPy seul, une demi-minute environ.
   Depuis la racine du dépôt :  python volumes/ECO3/code/08.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=2, suppress=True)

print("1. Quatre villages autour d'un lac, beta = 6 (exemple inventé)")
R4 = np.array([[0, .5, 0, .5], [.5, 0, .5, 0], [0, .5, 0, .5], [.5, 0, .5, 0]]); I4 = np.eye(4); inv = np.linalg.inv; LAC = {}
for r, l in ((.5, 0), (0, .5), (.5, -.5), (.5, .5)): v = 6 * inv(I4 - r * R4)[:, 0]; c = 6 * (inv(I4 - r * R4) @ inv(I4 - l * R4))[:, 0]; LAC[r, l] = (v, c); print(f"rho {r:>4}, lambda {l:>4} : x augmente de 1 en A {v} ; un choc de 6 en A {c}")

D, N = "donnees/", 48
def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T = lire("algerie/wilayas_2008.csv"); code, nom = [r["code"] for r in T], [r["wilaya"] for r in T]
pop, urb, ana = (np.array([float(r[k]) for r in T]) for k in ("population", "urbanisation", "analphabetisme"))
C = np.zeros((N, N))
for r in lire("algerie/contiguite_48.csv"): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); I = np.eye(N); X = np.column_stack([np.ones(N), urb / 10, ana / 10]); WX = np.column_stack([X, W @ X[:, 1:]])
ind = np.log(1000 * np.array([float(r["emploi"]) for r in lire("pme/industrie_2014.csv")]) / pop)
pme = np.log(1000 * np.array([float(r["pme"]) for r in lire("pme/pme_48.csv") if r["periode"] == "2022-12"]) / pop)

class Sac:
    """Vraisemblance du SAC sur une grille de rho et de lambda ; toutes les cartes (colonnes de Y) en même temps."""
    def __init__(s, W, X, M=None, G=np.round(np.arange(-1.4, .981, .02), 2)):
        M = W if M is None else M; s.W, s.M, s.X, s.G, s.n = W, M, X, G, len(W); s.dr, s.dl = (np.log(1 - np.outer(G, np.linalg.eigvals(Q).real)).sum(1) for Q in (W, M)); s.P = []
        for l in G: A = np.eye(s.n) - l * M; q = np.linalg.qr(A @ X)[0]; s.P.append(A - q @ (q.T @ A))
    def tranche(s, k, Y, T): U, V = s.P[k] @ Y, s.P[k] @ T; return s.dl[k] + s.dr[:, None] - s.n / 2 * np.log(((U * U).sum(0) - 2 * np.outer(s.G, (U * V).sum(0)) + np.outer(s.G ** 2, (V * V).sum(0))) / s.n)
    def surface(s, y): y = y[:, None]; return np.array([s.tranche(k, y, s.W @ y)[:, 0] for k in range(len(s.G))])        # lignes : lambda ; colonnes : rho
    def ajuste(s, Y):
        Y = Y.reshape(s.n, -1); T, j = s.W @ Y, np.arange(Y.shape[1]); b, r, l = np.full(len(j), -1e99), np.zeros(len(j)), np.zeros(len(j))
        for k in range(len(s.G)): L = s.tranche(k, Y, T); q = L.argmax(0); v = L[q, j]; m = v > b; b[m], r[m], l[m] = v[m], s.G[q[m]], s.G[k]
        return b, r, l
    def precis(s, y):
        """Affine le sommet pour une seule carte : vraisemblance, rho, lambda."""
        o, p = np.linalg.eigvals(s.W).real, np.linalg.eigvals(s.M).real
        def f(r, l): A = np.eye(s.n) - l * s.M; e = A @ (y - r * s.W @ y - s.X @ s.pentes(y, r, l)); return np.log(1 - r * o).sum() + np.log(1 - l * p).sum() - s.n / 2 * math.log(e @ e / s.n)
        _, a, b = (float(q[0]) for q in s.ajuste(y)); t = .01
        while t > 1e-5: _, u, v = max((f(a + i * t, b + j * t), a + i * t, b + j * t) for i in (-1, 0, 1) for j in (-1, 0, 1)); t, a, b = (t / 2 if (u, v) == (a, b) else t), u, v
        return f(a, b), a, b
    def pentes(s, y, r, l): A = np.eye(s.n) - l * s.M; return np.linalg.lstsq(A @ s.X, A @ (y - r * s.W @ y), rcond=None)[0]
def effets(om, r, b): d = b * (1 / (1 - r * om)).mean(); return d, b / (1 - r) - d, b / (1 - r)
om = np.linalg.eigvals(W).real; aic = lambda L, k: 2 * k - 2 * (float(L) - N / 2 * (math.log(2 * math.pi) + 1)); h = np.random.default_rng(88)
JEUX = {"aucune variable": X[:, :1], "urbanisation": X[:, :2], "urbanisation et analphabétisme": X}; S = {k: Sac(W, v) for k, v in JEUX.items()}; SG = Sac(W, WX); RES, SURF = {}, {}
print("\n2. Les deux dépendances changent de signe selon les variables")
for n, y in (("pme", pme), ("ind", ind)):
    for k, s in S.items(): L, r, l = s.precis(y); RES[n, k] = (r, l, aic(L, s.X.shape[1] + 3)); SURF[n, k] = s.surface(y); print(f"   {n}, {k:<31} : rho {r:5.2f}, lambda {l:5.2f} ; AIC {RES[n, k][2]:.1f}")
P = SURF["pme", "aucune variable"]; print(f"   sans variable, échanger rho et lambda change la vraisemblance de {abs(P - P.T).max():.1e} au plus")

print("\n3. Le SAC avec les deux variables"); s = S["urbanisation et analphabétisme"]; ETUDE = {}
for n, y in (("pme", pme), ("ind", ind)):
    r, l, a = RES[n, "urbanisation et analphabétisme"]; b = s.pentes(y, r, l); E = ETUDE[n] = dict(r=r, l=l, b=b, e=[effets(om, r, b[k]) for k in (1, 2)]); Lg, rg, lg = SG.precis(y); Ls = s.precis(y)[0]; E["LR"] = 2 * (Lg - Ls); E["gns"] = (rg, lg, aic(Lg, 8))
    A = I - l * W; e = A @ (y - r * W @ y - X @ b); Y = np.linalg.solve(I - r * W, (X @ b)[:, None] + np.linalg.solve(A, math.sqrt(e @ e / N) * h.normal(size=(N, 3000)))); E["p"] = (1 + (2 * (SG.ajuste(Y)[0] - s.ajuste(Y)[0]) >= E["LR"]).sum()) / 3001
    u = y - r * W @ y - X @ b; ce = lambda z: z - z.mean(); E["vague"], E["pluie"] = ce(r * W @ y), ce(l * W @ u); E["cor"] = float(np.corrcoef(E["vague"], E["pluie"])[0, 1])
    print(f"   {n} : rho {r:.2f}, lambda {l:.2f} ; urbanisation direct {E['e'][0][0]:.2f}, indirect {E['e'][0][1]:.2f}, total {E['e'][0][2]:.2f} ; analphabétisme direct {E['e'][1][0]:.2f}, indirect {E['e'][1][1]:.2f}, total {E['e'][1][2]:.2f} ; rapport indirect/direct {E['e'][1][1] / E['e'][1][0]:.2f} pour toutes les variables\n        ajouter les caractéristiques des voisines : LR {E['LR']:.2f}, p simulée {E['p']:.3f} (GNS : rho {rg:.2f}, lambda {lg:.2f}, AIC {E['gns'][2]:.1f}) ; corrélation entre la vague et la pluie {E['cor']:.2f}")

print("\n4. Que trouve le SAC dans des mondes connus ? Part des cartes avec rho > 0,3 et lambda < -0,3"); SIGNE = {}
def monde(n, G, Zx, k, S_):
    Wn = G.W; J = np.eye(n); Z = np.column_stack([Zx, Wn @ Zx[:, 1:]]); E = .35 * h.normal(size=(n, S_)); H = lambda r: inv(J - r * Wn); a = Zx @ [0, -.05, -.6]
    return {"SLX": lambda: (Z @ [0, -.01, -.32, -.24, -.54])[:, None] + E, "SAR": lambda: H(.5) @ (a[:, None] + E), "SEM": lambda: a[:, None] + H(.5) @ E, "SAC": lambda: H(.5) @ (a[:, None] + H(.3) @ E)}[k]()
def damier(c):
    k = np.arange(c * c).reshape(c, c); K = np.zeros((c * c, c * c))
    for a, b in ((k[:, 1:], k[:, :-1]), (k[1:], k[:-1])): K[a.ravel(), b.ravel()] = K[b.ravel(), a.ravel()] = 1
    K /= K.sum(1, keepdims=True); x = np.linalg.solve(np.eye(c * c) - .6 * K, h.normal(size=(c * c, 2))); x = (x - x.mean(0)) / x.std(0) * X[:, 1:].std(0) + X[:, 1:].mean(0); return K, np.column_stack([np.ones(c * c), x])
K, Zk = damier(22); GG = Sac(K, Zk, G=np.round(np.arange(-.96, .961, .04), 2)); VT = {"SLX": -.86, "SAR": -1.2, "SEM": -.6, "SAC": -1.2}
for n, G, Zx, S_ in ((48, s, X, 5000), (484, GG, Zk, 1000)):
    for k in VT:
        Y = monde(n, G, Zx, k, S_); L, r, l = G.ajuste(Y); t = np.array([G.pentes(Y[:, i], r[i], l[i])[2] / (1 - r[i]) for i in range(min(S_, 1000))]); SIGNE[n, k] = (100 * ((r > .3) & (l < -.3)).mean(), np.median(r), np.median(l), np.median(t), r.std(), l.std(), np.corrcoef(r, l)[0, 1]); q = SIGNE[n, k]; print(f"   {n:>3} territoires, vrai {k} : signature {q[0]:.0f} % ; médianes rho {q[1]:.2f}, lambda {q[2]:.2f} ; dispersion {q[4]:.2f} et {q[5]:.2f}, corrélation {q[6]:.2f} ; total de l'analphabétisme {q[3]:.2f} (vrai {VT[k]:.2f})")

print("\n5. Ce qui aide à séparer rho = 0,5 et lambda = 0,3 : la force de x"); FORCE = {}
for f in (0, 1, 2, 4):
    Y = np.linalg.solve(I - .5 * W, (f * X @ [0, 0, -.6])[:, None] + np.linalg.solve(I - .3 * W, .35 * h.normal(size=(N, 3000)))); _, r, l = s.ajuste(Y); FORCE[f] = (r.std(), l.std(), 100 * (r * l < 0).mean()); print(f"   x {f} fois : dispersion de rho {FORCE[f][0]:.2f}, de lambda {FORCE[f][1]:.2f} ; signes opposés dans {FORCE[f][2]:.0f} % des cartes")
