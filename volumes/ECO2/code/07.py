"""ECO2, chapitre 7 : unités isolées, asymétrie, connexité. NumPy seul, puis contrôle avec esda s'il est installé.
   Depuis la racine du dépôt :  python volumes/ECO2/code/07.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=3, suppress=True)

def par_ligne(B):
    """Normalise par ligne ; une ligne nulle reste nulle."""
    s = B.sum(axis=1, keepdims=True); return np.divide(B, s, out=np.zeros_like(B, dtype=float), where=s > 0)

def atteint(B):
    """T[i, j] vrai si un choc né en j arrive en i : i regarde j, directement ou par des intermédiaires."""
    T = B > 0
    for k in range(len(B)): T = T | np.outer(T[:, k], T[k])            # on ajoute les chemins qui passent par k
    return T | np.eye(len(B), dtype=bool)

def groupes(T):
    """Classe ensemble les territoires i et j tels que T[i, j] et T[j, i]."""
    M, vu, g = T & T.T, set(), []
    for i in range(len(T)):
        if i not in vu: c = [int(j) for j in np.flatnonzero(M[i])]; vu |= set(c); g.append(c)
    return sorted(g, key=len, reverse=True)

morceaux = lambda B: groupes(atteint(B + B.T))                         # sans tenir compte du sens
forts = lambda B: groupes(atteint(B))                                  # aller et retour possibles
fermes = lambda B: [c for c in forts(B) if not np.delete(B[c], c, axis=1).any()]    # ne regardent personne au-dehors

def moran(W, y, sans_isoles=False):
    z = y - y.mean(); n = len(y) - (int((W.sum(1) == 0).sum()) if sans_isoles else 0)
    return n / W.sum() * (z @ W @ z) / (z @ z)

def maximum(W, y, X):
    """Maximum de vraisemblance de y = X b + rho W y + e. Aperçu du volume ECO3."""
    n, om = len(y), np.linalg.eigvals(W); bas, haut = max(1 / om.real.min(), -5) if om.real.min() < -1e-9 else -5, 1 / om.real.max()
    M = np.eye(n) - X @ np.linalg.pinv(X); u, v = M @ y, M @ W @ y
    L = lambda r: -n / 2 * math.log(((u - r * v) ** 2).sum()) + np.log(1 - r * om).real.sum()
    a, b, g = bas + 1e-9, haut - 1e-9, (5 ** .5 - 1) / 2
    while b - a > 1e-11:
        c, d = b - g * (b - a), a + g * (b - a)
        if L(c) > L(d): b = d
        else: a = c
    return (a + b) / 2

print("1. Six villes : A-B-C, D-E, et F toute seule (exemple inventé)")
B6 = np.zeros((6, 6))
for i, j in ((0, 1), (1, 2), (3, 4)): B6[i, j] = B6[j, i] = 1
W6, y6 = par_ligne(B6), np.array([10, 20, 30, 40, 60, 50.])
print(W6); print("morceaux :", ["".join("ABCDEF"[i] for i in c) for c in morceaux(B6)]); print("Wy =", W6 @ y6)
print("valeurs propres :", np.sort(np.linalg.eigvals(W6).real)); print("(I - 0,5 W)^-1 ="); print(np.linalg.inv(np.eye(6) - .5 * W6))

print("\n2. A regarde B, B regarde C, C ne regarde personne (exemple inventé)")
N = np.array([[0, 1, 0], [0, 0, 1], [0, 0, 0.]]); print("valeurs propres :", np.linalg.eigvals(N)); print("W^3 nulle :", not (N @ N @ N).any()); print(np.linalg.inv(np.eye(3) - .5 * N))

print("\n3. Les 48 wilayas selon la matrice")
P = "donnees/algerie/"
pts = list(csv.DictReader(open(P + "points_48.csv", encoding="utf8"))); nom = [p["wilaya"] for p in pts]; code = [p["code"] for p in pts]; n = len(pts)
def lire(f, col=None):
    M = np.zeros((n, n))
    for r in csv.DictReader(open(P + f, encoding="utf8")): i, j = code.index(r["code_i"]), code.index(r["code_j"]); M[i, j] = M[j, i] = float(r[col]) if col else 1
    return M
D, C, A = lire("routes_48.csv", "km_vol"), lire("contiguite_48.csv"), lire("liaisons_aeriennes_2014.csv")
y = np.array([float(r["analphabetisme"]) for r in csv.DictReader(open(P + "wilayas_2008.csv", encoding="utf8"))])
H = D + np.diag([np.inf] * n)
def proches(k):
    K = np.zeros((n, n))
    for i, o in enumerate(np.argsort(H, axis=1, kind="stable")): K[i, o[:k]] = 1
    return K
seuil = lambda s: (H <= s) * 1.
print("matrice            isolées  morceaux  groupes forts  groupes fermés")
for t, B in (("contiguïté", C), ("seuil 100 km", seuil(100)), ("seuil 150 km", seuil(150)), ("seuil 300 km", seuil(300)), ("1 plus proche", proches(1)), ("4 plus proches", proches(4)), ("avions 2014", A)):
    print(f"{t:<18} {int(((B + B.T).sum(1) == 0).sum()):7d} {len(morceaux(B)):9d} {len(forts(B)):14d} {len([c for c in fermes(B) if B[c].any()]):15d}")
K4 = proches(4); T = atteint(K4); print("4 plus proches, tailles des groupes forts :", [len(c) for c in forts(K4)], "; hors du plus grand :", [[nom[i] for i in c] for c in forts(K4)[1:]])
for v in ("Béjaïa", "Adrar", "Tamanrasset", "Tindouf"): print(f"un choc à {v} atteint {T[:, nom.index(v)].sum() - 1} autres wilayas")

print("\n4. Que faire des 12 wilayas isolées à 100 km ?")
S = seuil(100); iso = S.sum(1) == 0; W0 = par_ligne(S); un = np.ones((n, 1)); print("isolées :", ", ".join(nom[i] for i in np.flatnonzero(iso)))
print(f"Moran avec n = 48 : {moran(W0, y):.4f} ; avec n = 36 : {moran(W0, y, True):.4f}")
R = S.copy(); R[iso] = proches(1)[iso]; R = np.maximum(R, R.T); g = ~iso
for t, W, yy, X in (("lignes de zéros", W0, y, un), ("zéros et constante propre", W0, y, np.column_stack([un, iso])), ("wilayas retirées", par_ligne(S[np.ix_(g, g)]), y[g], un[g]), ("reliées à la plus proche", par_ligne(R), y, un), ("4 plus proches", K4 / 4, y, un), ("contiguïté", par_ligne(C), y, un)):
    print(f"{t:<26} rho = {maximum(W, yy, X):.3f}")
print("morceaux restants après avoir relié chaque isolée à la plus proche :", len(morceaux(R)), [len(c) for c in morceaux(R)])

try:
    from esda import Moran; from libpysal.weights import W as Poids
except ImportError:
    print("esda absent : contrôle non fait")
else:
    w = Poids({i: [int(j) for j in np.flatnonzero(S[i])] for i in range(n)}, silence_warnings=True); print("esda, seuil de 100 km, Moran :", f"{Moran(y, w, permutations=0).I:.4f}")
