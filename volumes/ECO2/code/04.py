"""ECO2, chapitre 4 : les k plus proches voisins. NumPy seul, puis contrôle avec libpysal s'il est installé.
   Depuis la racine du dépôt :  python volumes/ECO2/code/04.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=3, suppress=True)
R = 6371.0

def grand_cercle(a, b):
    (l1, p1), (l2, p2) = [(math.radians(x), math.radians(y)) for x, y in (a, b)]
    h = math.sin((p2 - p1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin((l2 - l1) / 2) ** 2
    return 2 * R * math.asin(math.sqrt(h))

def plus_proches(D, k):
    """K : 1 si j est l'un des k plus proches de i. Ligne = celui qui choisit, colonne = celui qui est choisi."""
    H = D + np.diag([np.inf] * len(D)); K = np.zeros_like(D)
    for i, ordre in enumerate(np.argsort(H, axis=1, kind="stable")): K[i, ordre[:k]] = 1
    return K

def normaliser(M):
    s = M.sum(axis=1)
    if (s == 0).any(): raise ValueError("un territoire n'a aucun voisin")
    return M / s[:, None]

def groupes(K):
    """Territoires reliés entre eux, sans tenir compte du sens des liens."""
    S, vu, g = (K + K.T) > 0, set(), []
    for i in range(len(K)):
        if i in vu: continue
        pile, c = [i], []
        while pile:
            j = pile.pop()
            if j not in vu: vu.add(j); c.append(j); pile += list(np.flatnonzero(S[j]))
        g.append(c)
    return g

def moran(W, y):
    z = y - y.mean(); return len(y) / W.sum() * (z @ W @ z) / (z @ z)

print("1. Cinq communes sur une route, aux km 0, 2, 5, 9 et 20 (exemple inventé), k = 2")
x = np.array([0, 2, 5, 9, 20.]); D5 = abs(x[:, None] - x); K5 = plus_proches(D5, 2); y5 = np.array([10, 20, 30, 40, 50.])
print(K5); print("choisie par :", K5.sum(axis=0)); print("Wy =", normaliser(K5) @ y5)

print("\n2. Les 48 chefs-lieux")
P = "donnees/algerie/"
pts = list(csv.DictReader(open(P + "points_48.csv", encoding="utf8"))); nom = [p["wilaya"] for p in pts]; n = len(pts)
q = [(float(p["lon_ville"]), float(p["lat_ville"])) for p in pts]
D = np.array([[grand_cercle(a, b) for b in q] for a in q]); H = np.sort(D + np.diag([np.inf] * n), axis=1)
y = np.array([float(r["analphabetisme"]) for r in csv.DictReader(open(P + "wilayas_2008.csv", encoding="utf8"))])
print(" k groupes réciproques  union  choisie au plus  jamais choisies  plus loin  Moran")
for k in (1, 2, 3, 4, 5, 6, 8, 10):
    K = plus_proches(D, k); r = K.sum(axis=0)
    print(f"{k:2d} {len(groupes(K)):7d} {int((K * K.T).sum() / 2):11d} {int(((K + K.T) > 0).sum() / 2):6d} {int(r.max()):16d} {int((r == 0).sum()):16d} {H[:, k-1].max():7.0f} km {moran(K / k, y):6.3f}")

print("\n3. Avec k = 4")
K = plus_proches(D, 4)
for v in ("Béjaïa", "Tamanrasset", "Tindouf"):
    i = nom.index(v); o = np.argsort(D[i])[1:5]
    print(f"{v} choisit", ", ".join(f"{nom[j]} ({D[i, j]:.0f} km)" for j in o), "; choisie par", ", ".join(nom[j] for j in np.flatnonzero(K[:, i])) or "personne")
v = np.linalg.eigvals(K / 4); print("valeurs propres non réelles :", int((abs(v.imag) > 1e-9).sum()), " plus grand module :", round(abs(v).max(), 6))
for t, S in (("union", (K + K.T > 0) * 1.), ("moyenne (K + K')/2", (K + K.T) / 2)): print(f"Moran, {t} : {moran(normaliser(S), y):.3f}")
print("liens réciproques seulement, wilayas isolées :", ", ".join(nom[i] for i in np.flatnonzero((K * K.T).sum(1) == 0)))
i = nom.index("Batna"); o = np.argsort(D[i])[1:7]; print("Batna :", ", ".join(f"{nom[j]} {D[i, j]:.2f}" for j in o))

try:
    from libpysal.weights import KNN
except ImportError:
    print("libpysal absent : contrôle non fait")
else:
    w = KNN.from_array(np.array(q), k=4, distance_metric="arc", radius=R, silence_warnings=True)
    L = np.zeros((n, n))
    for i, vs in w.neighbors.items(): L[i, vs] = 1
    print("mêmes voisins que libpysal, k = 4 :", bool((L == K).all()))
