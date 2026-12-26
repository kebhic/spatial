"""ECO2, chapitre 5 : réseaux, routes et flux. NumPy seul, puis contrôle avec SciPy s'il est installé.
   Depuis la racine du dépôt :  python volumes/ECO2/code/05.py"""
import csv
import numpy as np
np.set_printoptions(precision=3, suppress=True)

def dijkstra(L, s):
    """Distances depuis s. L[i, j] : longueur de la route directe, inf s'il n'y en a pas."""
    d = np.full(len(L), np.inf); d[s] = 0; fixe = np.zeros(len(L), bool)
    for _ in range(len(L)):
        u = np.argmin(np.where(fixe, np.inf, d)); fixe[u] = True       # la plus proche des villes non fixées
        d = np.minimum(d, d[u] + L[u])                                 # passer par u est-il plus court ?
    return d

def reseau(n, routes):
    L = np.full((n, n), np.inf)
    for i, j, km in routes: L[i, j] = L[j, i] = km
    return L

def normaliser(M):
    s = M.sum(axis=1)
    if (s == 0).any(): raise ValueError("un territoire n'a aucun voisin")
    return M / s[:, None]

def inverse(D, a=1):
    H = D + np.diag([np.inf] * len(D)); return normaliser(H ** -float(a))

def plus_proches(D, k):
    H = D + np.diag([np.inf] * len(D)); K = np.zeros_like(D)
    for i, o in enumerate(np.argsort(H, axis=1, kind="stable")): K[i, o[:k]] = 1
    return K

def moran(W, y):
    z = y - y.mean(); return len(y) / W.sum() * (z @ W @ z) / (z @ z)

print("1. Quatre villes A, B, C, D (exemple inventé)")
routes = [(0, 1, 10), (1, 2, 15), (2, 3, 5), (0, 2, 40)]
L4 = reseau(4, routes); D4 = np.array([dijkstra(L4, s) for s in range(4)]); print(D4); print("W, distance inverse :"); print(inverse(D4))
L4b = reseau(4, routes[:3] + [(0, 2, 12)]); D4b = np.array([dijkstra(L4b, s) for s in range(4)])
print("Avec un tunnel de 12 km entre A et C, ligne de A :", D4b[0], "poids", inverse(D4b)[0])

print("\n2. Camions par semaine entre trois villes (exemple inventé)")
F3 = np.array([[0, 30, 10], [20, 0, 20], [5, 15, 0.]]); y3 = np.array([10, 20, 40.])
print("vers les clients :"); print(normaliser(F3)); print("Wy =", normaliser(F3) @ y3)
print("depuis les fournisseurs :"); print(normaliser(F3.T)); print("Wy =", normaliser(F3.T) @ y3)

print("\n3. Les 48 chefs-lieux, à vol d'oiseau et par la route")
P = "donnees/algerie/"
pts = list(csv.DictReader(open(P + "points_48.csv", encoding="utf8"))); nom = [p["wilaya"] for p in pts]; code = [p["code"] for p in pts]; n = len(pts)
vol, route = np.zeros((n, n)), np.zeros((n, n))
for r in csv.DictReader(open(P + "routes_48.csv", encoding="utf8")):
    i, j = code.index(r["code_i"]), code.index(r["code_j"]); vol[i, j] = vol[j, i] = float(r["km_vol"]); route[i, j] = route[j, i] = float(r["km_route"])
y = np.array([float(r["analphabetisme"]) for r in csv.DictReader(open(P + "wilayas_2008.csv", encoding="utf8"))])
h = np.triu_indices(n, 1); detour = route[h] / vol[h]; print(f"détour médian : {np.median(detour):.2f}   du plus faible au plus fort : {detour.min():.2f} à {detour.max():.2f}")
for a, b in (("Alger", "Béjaïa"), ("Béjaïa", "Jijel"), ("Béjaïa", "Sétif"), ("Tamanrasset", "Illizi"), ("Alger", "Tamanrasset"), ("Bordj Bou Arreridj", "M'Sila")):
    i, j = nom.index(a), nom.index(b); print(f"{a} - {b} : {vol[i, j]:.0f} km à vol d'oiseau, {route[i, j]:.0f} km par la route")
Kv, Kr = plus_proches(vol, 4), plus_proches(route, 4); print("quatre plus proches : choix communs", int((Kv * Kr).sum()), "sur", 4 * n)
for t, f in (("4 plus proches", lambda D: plus_proches(D, 4) / 4), ("distance inverse", inverse), ("distance inverse au carré", lambda D: inverse(D, 2))):
    print(f"Moran, {t} : vol {moran(f(vol), y):.3f}, route {moran(f(route), y):.3f}")

print("\n4. Les liaisons aériennes de 2014")
A = np.zeros((n, n))
for r in csv.DictReader(open(P + "liaisons_aeriennes_2014.csv", encoding="utf8")): i, j = code.index(r["code_i"]), code.index(r["code_j"]); A[i, j] = A[j, i] = 1
print(int(A.sum() / 2), "liaisons ; wilayas sans liaison :", int((A.sum(1) == 0).sum()), "; Alger en a", int(A[nom.index("Alger")].sum()))
print("Tamanrasset :", ", ".join(nom[j] for j in np.flatnonzero(A[nom.index("Tamanrasset")])))

print("\n5. Le commerce entre huit pays, 2006, en %")
pays = ["DZA", "MAR", "TUN", "LBY", "MRT", "FRA", "ITA", "ESP"]; F = np.zeros((8, 8)); pib = np.zeros(8)
for r in csv.DictReader(open("donnees/commerce/flux_2006.csv", encoding="utf8")):
    i, j = pays.index(r["origine"]), pays.index(r["destination"]); F[i, j] = float(r["flux"]); pib[i] = float(r["pib_origine"])
We, Wm = normaliser(F), normaliser(F.T); print("   ", pays); np.set_printoptions(precision=1, suppress=True)
for t, W in (("clients", We), ("fournisseurs", Wm)):
    print(t)
    for i, p in enumerate(pays): print(p, 100 * W[i])

try:
    from scipy.sparse.csgraph import dijkstra as dj
except ImportError:
    print("SciPy absent : contrôle non fait")
else:
    print("mêmes distances que SciPy :", bool(np.allclose(dj(np.where(np.isinf(L4), 0, L4)), D4)))
