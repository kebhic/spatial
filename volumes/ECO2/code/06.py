"""ECO2, chapitre 6 : normaliser, par ligne ou par le rayon spectral. NumPy seul, puis contrôle avec SciPy s'il est installé.
   Depuis la racine du dépôt :  python volumes/ECO2/code/06.py"""
import csv
import numpy as np
np.set_printoptions(precision=3, suppress=True)

def par_ligne(B):
    s = B.sum(axis=1)
    if (s == 0).any(): raise ValueError("un territoire n'a aucun voisin")
    return B / s[:, None]

def rayon(B):
    """Le plus grand module des valeurs propres."""
    return abs(np.linalg.eigvals(B)).max()

def puissances(B, tours):
    """La méthode des puissances : on multiplie, on regarde de combien la somme a grandi."""
    v, r = np.ones(len(B)), []
    for _ in range(tours): u = B @ v; r.append(u.sum() / v.sum()); v = u
    return np.array(r)

def choc(W, rho, x):
    """Effet total d'un choc x quand y = rho W y + x."""
    return np.linalg.solve(np.eye(len(W)) - rho * W, x)

def moran(W, y):
    z = y - y.mean(); return len(y) / W.sum() * (z @ W @ z) / (z @ z)

def maximum(W, y):
    """Maximum de vraisemblance de y = a + rho W y + e. Aperçu du volume ECO3. Rend rho et la log-vraisemblance."""
    n, om = len(y), np.linalg.eigvals(W); bas, haut = 1 / om.real.min(), 1 / om.real.max()
    def L(r):
        e = y - r * W @ y; e = e - e.mean()
        return -n / 2 * (np.log(2 * np.pi * (e @ e) / n) + 1) + np.log(1 - r * om).real.sum()
    a, b, g = bas + 1e-9 * (haut - bas), haut - 1e-9 * (haut - bas), (5 ** .5 - 1) / 2
    while b - a > 1e-10 * (haut - bas):                                # section dorée
        c, d = b - g * (b - a), a + g * (b - a)
        if L(c) > L(d): b = d
        else: a = c
    return (a + b) / 2, L((a + b) / 2)

print("1. Quatre villes : A, B, C forment un triangle, D ne touche que C (exemple inventé)")
C4 = np.array([[0, 1, 1, 0], [1, 0, 1, 0], [1, 1, 0, 1], [0, 0, 1, 0.]]); y4 = np.array([10, 20, 30, 40.]); un = np.ones(4)
print("méthode des puissances :", puissances(C4, 7)); t4 = rayon(C4); print(f"rayon spectral : {t4:.4f}")
for t, W in (("par ligne", par_ligne(C4)), ("par le rayon", C4 / t4)):
    print(t); print(W); print("sommes des lignes", W.sum(1), " Wy =", W @ y4, " choc de 1 partout, rho = 0,5 :", choc(W, .5, un))

print("\n2. Les 48 wilayas, contiguïté")
P = "donnees/algerie/"
pts = list(csv.DictReader(open(P + "points_48.csv", encoding="utf8"))); nom = [p["wilaya"] for p in pts]; code = [p["code"] for p in pts]; n = len(pts)
C, D = np.zeros((n, n)), np.zeros((n, n))
for r in csv.DictReader(open(P + "contiguite_48.csv", encoding="utf8")): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
for r in csv.DictReader(open(P + "routes_48.csv", encoding="utf8")): i, j = code.index(r["code_i"]), code.index(r["code_j"]); D[i, j] = D[j, i] = float(r["km_route"])
y = np.array([float(r["analphabetisme"]) for r in csv.DictReader(open(P + "wilayas_2008.csv", encoding="utf8"))])
tC = rayon(C); print(f"voisines en moyenne {C.sum() / n:.3f}, rayon {tC:.4f}, maximum {C.sum(1).max():.0f} ; plus petite valeur propre / rayon {np.linalg.eigvalsh(C).min() / tC:.3f}")
print("                     Moran     rho   log-vraisemblance")
for t, W in (("brute", C), ("divisée par 8", C / 8), ("divisée par le rayon", C / tC), ("par ligne", par_ligne(C))):
    r, l = maximum(W, y); print(f"{t:<20} {moran(W, y):.4f}  {r:.4f}  {l:.4f}")

print("\n3. Un choc de 1 dans toutes les wilayas, rho = 0,5, matrice divisée par le rayon")
B = np.divide(1, D, out=np.zeros((n, n)), where=D > 0); tB = rayon(B)
for t, W in (("contiguïté", C / tC), ("distance inverse par la route", B / tB)):
    e = choc(W, .5, np.ones(n)); o = np.argsort(e); print(t, ":", ", ".join(f"{nom[i]} {e[i]:.2f}" for i in dict.fromkeys([*o[:3], nom.index("Béjaïa"), nom.index("Alger"), *o[-3:]])))
print("par ligne, partout :", choc(par_ligne(C), .5, np.ones(n)).round(6).min(), "à", choc(par_ligne(C), .5, np.ones(n)).round(6).max())

try:
    from scipy.sparse.linalg import eigsh
except ImportError:
    print("SciPy absent : contrôle non fait")
else:
    print("même rayon que SciPy :", bool(abs(eigsh(C, k=1, which="LA", return_eigenvectors=False)[0] - tC) < 1e-9))
