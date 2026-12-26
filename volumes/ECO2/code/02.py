"""ECO2, chapitre 2 : construire W à la main. Tout avec NumPy, puis contrôle avec libpysal s'il est installé.
   Depuis la racine du dépôt :  python volumes/ECO2/code/02.py"""
import csv
import numpy as np
np.set_printoptions(precision=3, suppress=True)

def contiguite(n, liens):
    """Matrice C : 1 si i et j se touchent, 0 sinon."""
    C = np.zeros((n, n))
    for i, j in liens:
        C[i, j] = C[j, i] = 1
    return C

def normaliser(C):
    """Divise chaque ligne par sa somme. Refuse un territoire sans voisin."""
    d = C.sum(axis=1)
    if (d == 0).any(): raise ValueError("un territoire n'a aucun voisin")
    return C / d[:, None]

print("1. Trois wilayas : Tizi Ouzou, Béjaïa, Jijel")
C3 = contiguite(3, [(0, 1), (1, 2)]); W3 = normaliser(C3)
y3 = np.array([22.0, 24.2, 21.1])
print(W3); print("Wy =", W3 @ y3); print("W2 =\n", W3 @ W3)

print("\n2. Grille 2 x 2, données simulées")
y4 = np.array([10, 12, 20, 30.])
tour = contiguite(4, [(0, 1), (0, 2), (1, 3), (2, 3)])
reine = contiguite(4, [(0, 1), (0, 2), (1, 3), (2, 3), (0, 3), (1, 2)])
print("tour  Wy =", normaliser(tour) @ y4); print("reine Wy =", normaliser(reine) @ y4)

print("\n3. Cinq wilayas")
noms = ["Béjaïa", "Bouira", "Tizi Ouzou", "Sétif", "Bordj Bou Arreridj"]
C5 = contiguite(5, [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 4), (3, 4)]); W5 = normaliser(C5)
y5 = np.array([24.2, 22.4, 22.0, 22.2, 22.7])
print(W5); print("Wy =", W5 @ y5)

print("\n4. Les 48 wilayas")
D = "donnees/algerie/"
t = list(csv.DictReader(open(D + "wilayas_2008.csv", encoding="utf8")))
rang = {r["code"]: k for k, r in enumerate(t)}
liens = [(rang[r["code_i"]], rang[r["code_j"]]) for r in csv.DictReader(open(D + "contiguite_48.csv", encoding="utf8"))]
C = contiguite(48, liens); W = normaliser(C); y = np.array([float(r["analphabetisme"]) for r in t])
Wy = W @ y
print("liens :", int(C.sum() / 2), " sommes des lignes toutes égales à 1 :", np.allclose(W.sum(1), 1))
for k, c in enumerate(["06", "10", "15", "19", "34"]):
    print(f"{noms[k]:<20} 5 wilayas : {(W5 @ y5)[k]:.3f}   48 wilayas : {Wy[rang[c]]:.3f}")

try:
    from libpysal.weights import W as Poids, lag_spatial
except ImportError:
    print("libpysal absent : contrôle non fait")
else:
    w = Poids({i: [int(j) for j in np.flatnonzero(C[i])] for i in range(48)}, silence_warnings=True); w.transform = "r"
    print("écart maximal avec libpysal :", f"{abs(lag_spatial(w, y) - Wy).max():.0e}")
