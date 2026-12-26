"""ECO2, chapitre 8 : choisir W et mesurer la sensibilité au choix. NumPy seul. Durée : moins d'une minute.
   Depuis la racine du dépôt :  python volumes/ECO2/code/08.py"""
import csv
import numpy as np
np.set_printoptions(precision=3, suppress=True)
P, n = "donnees/algerie/", 48

def moran(W, y): z = y - y.mean(); return z @ W @ z / (z @ z)          # W normalisée par ligne, sans isolé

def maximum(W, y, om=None):
    """Maximum de vraisemblance de y = a + rho W y + e, sur une grille puis affiné. Rend rho, la log-vraisemblance et la fonction."""
    om = np.linalg.eigvals(W) if om is None else om; bas, haut = max(1 / om.real.min(), -2), 1 / om.real.max(); m = len(y)
    u, v = y - y.mean(), W @ y; v = v - v.mean(); a, b, c = u @ u, u @ v, v @ v
    L = lambda r: -m / 2 * (np.log(2 * np.pi * (a - 2 * r * b + r * r * c) / m) + 1) + np.log(1 - np.multiply.outer(r, om)).real.sum(-1)
    g = np.linspace(bas + 1e-6, haut - 1e-6, 401)
    for _ in range(3): i = L(g).argmax(); g = np.linspace(g[max(i - 1, 0)], g[min(i + 1, len(g) - 1)], 41)
    r = g[L(g).argmax()]; return r, L(r), L

print("1. Quatre villes sur une ligne (exemple inventé)")
y4 = np.array([2, 4, 8, 10.]); W1 = np.array([[0, 1, 0, 0], [.5, 0, .5, 0], [0, .5, 0, .5], [0, 0, 1, 0]]); W2 = (np.ones((4, 4)) - np.eye(4)) / 3
print("Moran : voisines immédiates", round(moran(W1, y4), 3), "; toutes les autres", round(moran(W2, y4), 3), "; moitié-moitié", round(moran((W1 + W2) / 2, y4), 3))

pts = list(csv.DictReader(open(P + "points_48.csv", encoding="utf8"))); code = [p["code"] for p in pts]
def lire(f, col=None):
    M = np.zeros((n, n))
    for r in csv.DictReader(open(P + f, encoding="utf8")): i, j = code.index(r["code_i"]), code.index(r["code_j"]); M[i, j] = M[j, i] = float(r[col]) if col else 1
    return M
C, vol, route = lire("contiguite_48.csv"), lire("routes_48.csv", "km_vol"), lire("routes_48.csv", "km_route"); vol, route = vol + np.diag([np.inf] * n), route + np.diag([np.inf] * n)
def proches(D, k):
    K = np.zeros((n, n))
    for i, o in enumerate(np.argsort(D, axis=1, kind="stable")): K[i, o[:k]] = 1
    return K
C2 = (C + C @ C > 0) * 1.; np.fill_diagonal(C2, 0)
FAMILLE = {"Contiguïté": C, "Contiguïté, ordres 1 et 2": C2, **{f"{k} plus proches": proches(vol, k) for k in (3, 4, 5, 6, 8, 10)}, "Seuil de 722 km": (vol <= 722) * 1.,
           "Distance inverse": 1 / vol, "Distance inverse, carré": vol ** -2, "Distance inverse, cube": vol ** -3, "4 plus proches, route": proches(route, 4), "Route inverse, carré": route ** -2}
W = {k: B / B.sum(axis=1, keepdims=True) for k, B in FAMILLE.items()}; A = np.stack(list(W.values())); noms = list(W)
t = list(csv.DictReader(open(P + "wilayas_2008.csv", encoding="utf8"))); h = np.random.default_rng(8); B = 9999; RES = {}
for v in ("analphabetisme", "urbanisation"):
    y = np.array([float(r[v]) for r in t]); z = y - y.mean(); I = np.array([moran(w, y) for w in A])
    Z = np.stack([h.permutation(z) for _ in range(B)], axis=1); IP = np.stack([(Z * (w @ Z)).sum(0) for w in A]) / (z @ z)    # les mêmes permutations pour toutes les matrices
    p = ((IP >= I[:, None] - 1e-12).sum(1) + 1) / (B + 1); petit = ((B - np.argsort(np.argsort(IP, axis=1), axis=1)) / B).min(0)       # plus petite p de chaque permutation
    M = [maximum(w, y) for w in A]; L = np.array([m[1] for m in M]); poids = np.exp(L - L.max()); poids /= poids.sum(); eff = np.array([1 / (1 - m[0]) for m in M])
    print(f"\n2. {v}\n{'matrice':<27} liens  Moran      p    rho  effet  log-vrais.  poids")
    for k, w in enumerate(A): print(f"{noms[k]:<27} {(w > 0).sum() / n:5.1f} {I[k]:6.3f} {p[k]:6.4f} {M[k][0]:6.3f} {eff[k]:6.2f} {L[k]:11.2f} {poids[k]:6.3f}")
    pc = (np.sum(petit <= p.min()) + 1) / (B + 1); faux = (petit <= .05).mean()
    print(f"p < 0,05 pour {(p < .05).sum()} matrices sur {len(A)} ; plus petite p : {p.min():.4f} ; corrigée du choix : {pc:.4f} ; fausses découvertes si l'on garde la plus petite : {faux:.3f}")
    print(f"effet total moyen, pondéré par la vraisemblance : {poids @ eff:.2f}")
    f = M[0][2]; g = np.linspace(-.9, .999, 19001); g = g[f(g) >= M[0][1] - 1.9207]; print(f"contiguïté : intervalle de confiance à 95 % pour rho, de {g[0]:.2f} à {g[-1]:.2f}, donc effet de {1 / (1 - g[0]):.2f} à {1 / (1 - g[-1]):.2f}")
    RES[v] = dict(I=I, p=p, rho=np.array([m[0] for m in M]), eff=eff, L=L, poids=poids, pc=pc, faux=faux, ic=(g[0], g[-1]), bande=np.quantile(IP, [.025, .975], axis=1))

print("\n3. Données simulées : la vraie matrice est la contiguïté. La plus grande vraisemblance la retrouve-t-elle ?")
OM = [np.linalg.eigvals(w) for w in A]; SIM = {}
for r0 in (.3, .6):
    G = np.linalg.inv(np.eye(n) - r0 * A[0]); R = np.array([[maximum(w, yy, o)[:2] for w, o in zip(A, OM)] for yy in (G @ h.normal(size=(n, 1000))).T])
    SIM[r0] = ((R[:, :, 1].argmax(1) == 0).mean(), R[:, :, 0].mean(0)); print(f"rho = {r0} : retrouvée {100 * SIM[r0][0]:.0f} fois sur 100 ; rho moyen estimé avec la vraie matrice {SIM[r0][1][0]:.2f}, avec 4 plus proches {SIM[r0][1][3]:.2f}, avec le seuil de 722 km {SIM[r0][1][8]:.2f}")
