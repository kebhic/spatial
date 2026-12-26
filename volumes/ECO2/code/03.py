"""ECO2, chapitre 3 : distances, seuils et distance inverse. NumPy seul, puis contrôle avec libpysal s'il est installé.
   Depuis la racine du dépôt :  python volumes/ECO2/code/03.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=3, suppress=True)
R = 6371.0                                   # rayon moyen de la Terre, en km

def grand_cercle(a, b):
    """Distance en km entre deux points (longitude, latitude) donnés en degrés."""
    (l1, p1), (l2, p2) = [(math.radians(x), math.radians(y)) for x, y in (a, b)]
    h = math.sin((p2 - p1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin((l2 - l1) / 2) ** 2
    return 2 * R * math.asin(math.sqrt(h))

def normaliser(M):
    s = M.sum(axis=1)
    if (s == 0).any(): raise ValueError("un territoire n'a aucun voisin")
    return M / s[:, None]

def par_seuil(D, s):
    B = (D <= s).astype(float); np.fill_diagonal(B, 0); return B

def puissance(D, a):
    M = np.zeros_like(D); h = ~np.eye(len(D), dtype=bool); M[h] = D[h] ** -a; return M

def moran(W, y):
    z = y - y.mean(); return len(y) / W.sum() * (z @ W @ z) / (z @ z)

print("1. Trois villes, distances 5, 3 et 4 (exemple inventé)")
xy = [(0, 0), (3, 4), (3, 0)]; D3 = np.array([[math.dist(a, b) for b in xy] for a in xy]); y3 = np.array([10, 20, 40.])
print(D3)
for a in (1, 2): W = normaliser(puissance(D3, a)); print(f"alpha = {a}\n", W, "\nWy =", W @ y3)

print("\n2. Les 48 chefs-lieux")
P = "donnees/algerie/"
pts = list(csv.DictReader(open(P + "points_48.csv", encoding="utf8"))); nom = [p["wilaya"] for p in pts]; n = len(pts)
q = [(float(p["lon_ville"]), float(p["lat_ville"])) for p in pts]
D = np.array([[grand_cercle(a, b) for b in q] for a in q])
y = np.array([float(r["analphabetisme"]) for r in csv.DictReader(open(P + "wilayas_2008.csv", encoding="utf8"))])
i = nom.index("Alger"); j = nom.index("Blida"); print(f"Alger - Blida : {D[i, j]:.1f} km")
hors = D + np.diag([np.inf] * n); proche = hors.min(axis=1); k = proche.argmax()
print(f"seuil sans territoire isolé : {proche[k]:.1f} km, imposé par {nom[k]} (la plus proche : {nom[hors[k].argmin()]})")

print("\n3. Effet du seuil")
for s in (50, 100, 150, 200, 300, 500, 722):
    v = par_seuil(D, s).sum(axis=1); print(f"{s:4d} km : {int(v.sum() / 2):4d} liens, {v.mean():5.2f} voisines en moyenne, maximum {int(v.max()):2d}, isolées {int((v == 0).sum()):2d}")

print("\n4. Effet de la puissance")
b = nom.index("Béjaïa")
for a in (0.5, 1, 2, 3, 4):
    W = normaliser(puissance(D, a)); w = W[b]; o = np.argsort(-w)[:3]
    print(f"alpha = {a:<3} : Moran {moran(W, y):.3f}, voisines équivalentes de Béjaïa {1 / (w ** 2).sum():4.1f}, poids", ", ".join(f"{nom[m]} {w[m]:.3f}" for m in o))

print("\n5. Le piège des degrés")
G = np.array([[math.dist(a, b) for b in q] for a in q]) + np.diag([np.inf] * n)
faux = [m for m in range(n) if G[m].argmin() != hors[m].argmin()]
print(len(faux), "wilayas changent de plus proche voisine :", ", ".join(nom[m] for m in faux))

try:
    from libpysal.weights import DistanceBand
except ImportError:
    print("libpysal absent : contrôle non fait")
else:
    w = DistanceBand(q, threshold=100, distance_metric="arc", radius=R, silence_warnings=True)
    print("mêmes liens que libpysal à 100 km :", int(w.s0 / 2) == int(par_seuil(D, 100).sum() / 2))
