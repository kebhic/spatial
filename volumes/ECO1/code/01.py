"""ECO1, chapitre 1 : quand les moindres carrés oublient la carte. NumPy seul.
   Depuis la racine du dépôt :  python volumes/ECO1/code/01.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=3, suppress=True)

def mco(X, y):
    """Moindres carrés ordinaires : coefficients, écarts-types habituels, résidus et R2."""
    b = np.linalg.solve(X.T @ X, X.T @ y); e = y - X @ b; s2 = e @ e / (len(y) - X.shape[1])
    return b, np.sqrt(s2 * np.diag(np.linalg.inv(X.T @ X))), e, 1 - e @ e / ((y - y.mean()) ** 2).sum()

def moran_residus(X, e, W):
    """Moran des résidus, puis moyenne, z et p unilatérale si les erreurs sont normales et indépendantes."""
    n, k = X.shape; M = np.eye(n) - X @ np.linalg.inv(X.T @ X) @ X.T; A = M @ W; c = n / W.sum(); I = c * (e @ W @ e) / (e @ e)
    m = c * np.trace(A) / (n - k); v = c * c * (np.trace(A @ M @ W.T) + np.trace(A @ A) + np.trace(A) ** 2) / ((n - k) * (n - k + 2)) - m * m
    z = (I - m) / math.sqrt(v); return I, m, z, .5 * math.erfc(z / math.sqrt(2))

def erreurs_spatiales(X, y, W):
    """Aperçu du volume ECO3 : y = Xb + u, u = l W u + e, par maximum de vraisemblance. Rend l, b et les écarts-types de b."""
    n = len(y); om = np.linalg.eigvals(W).real
    def L(l): A = np.eye(n) - l * W; e = mco(A @ X, A @ y)[2]; return -n / 2 * math.log(e @ e / n) + np.log(1 - l * om).sum()
    g = np.linspace(-.99, .99, 199)
    for _ in range(4): i = int(np.argmax([L(l) for l in g])); g = np.linspace(g[max(i - 1, 0)], g[min(i + 1, len(g) - 1)], 21)
    l = g[int(np.argmax([L(v) for v in g]))]; A = np.eye(n) - l * W; b, _, e, _ = mco(A @ X, A @ y); return l, b, np.sqrt(e @ e / n * np.diag(np.linalg.inv((A @ X).T @ (A @ X))))

print("1. Cinq villes sur une route : A, B, C, D, E (exemple inventé)")
x5, y5 = np.array([1, 3, 2, 3, 1.]), np.array([14, 17, 14, 15, 10.]); X5 = np.column_stack([np.ones(5), x5])
W5 = np.array([[0, 1, 0, 0, 0], [.5, 0, .5, 0, 0], [0, .5, 0, .5, 0], [0, 0, .5, 0, .5], [0, 0, 0, 1, 0]])
b, s, e, r2 = mco(X5, y5); print("coefficients", b, " écart-type de la pente", round(s[1], 3), " R2", round(r2, 3)); print("résidus", e)
z5 = y5 - y5.mean(); print("Moran de y :", round(z5 @ W5 @ z5 / (z5 @ z5), 3), "  Moran des résidus :", round(moran_residus(X5, e, W5)[0], 3), "  moyenne attendue :", round(moran_residus(X5, e, W5)[1], 3))

print("\n2. Les 48 wilayas : analphabétisme et urbanisation, 2008")
P, n = "donnees/algerie/", 48; t = list(csv.DictReader(open(P + "wilayas_2008.csv", encoding="utf8"))); code = [r["code"] for r in t]; nom = [r["wilaya"] for r in csv.DictReader(open(P + "points_48.csv", encoding="utf8"))]; C = np.zeros((n, n))
for r in csv.DictReader(open(P + "contiguite_48.csv", encoding="utf8")): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); y, u = (np.array([float(r[v]) for r in t]) for v in ("analphabetisme", "urbanisation")); un = np.ones(n)
zone = [np.array([r["zone"] == z for r in t], float) for z in ("Nord", "Sud")]
MOD = {"moyenne seule": np.column_stack([un]), "urbanisation": np.column_stack([un, u]), "urbanisation et zones": np.column_stack([un, u, *zone])}; RES = {}
for k, X in MOD.items():
    b, s, e, r2 = mco(X, y); I = moran_residus(X, e, W); RES[k] = (b, s, e, r2, I)
    print(f"{k:<22} coefficients {b}  écarts-types {s}  R2 {r2:.3f}\n{'':<22} Moran des résidus {I[0]:.3f}  (attendu {I[1]:.3f})  z = {I[2]:.2f}  p = {I[3]:.4f}")
e = RES["urbanisation"][2]; o = np.argsort(e); print("sous-estimées :", ", ".join(f"{nom[i]} {e[i]:+.1f}" for i in o[::-1][:5])); print("surestimées :", ", ".join(f"{nom[i]} {e[i]:+.1f}" for i in o[:5]))
for k in ("urbanisation", "urbanisation et zones"): l, b, s = erreurs_spatiales(MOD[k], y, W); RES["spatial, " + k] = (l, b, s); print(f"erreurs spatiales, {k} : dépendance {l:.3f}, pente {b[1]:.3f} (écart-type {s[1]:.3f})")

print("\n3. Deux variables sans aucun lien, mais toutes deux regroupées sur la carte (données simulées)")
h = np.random.default_rng(1); SIM = {}
for r in (0, .3, .5, .7, .9):
    G = np.linalg.inv(np.eye(n) - r * W); Y, Q = G @ h.normal(size=(n, 10000)), G @ h.normal(size=(n, 10000)); Y -= Y.mean(0); Q -= Q.mean(0)
    p = (Q * Y).sum(0) / (Q * Q).sum(0); s = np.sqrt(((Y - p * Q) ** 2).sum(0) / (n - 2) / (Q * Q).sum(0)); V = G @ G.T; ne = n * (np.trace(V) / n) / (V.sum() / n)
    SIM[r] = ((abs(p / s) > 2.0129).mean(), ne); print(f"dépendance {r} : pente jugée significative à 5 % dans {100 * SIM[r][0]:.1f} % des cas ; pour une moyenne, 48 wilayas en valent {ne:.1f}")
G = np.linalg.inv(np.eye(n) - .7 * W); Y, Q = G @ h.normal(size=(n, 10000)), h.normal(size=(n, 10000)); Y -= Y.mean(0); Q -= Q.mean(0)
p = (Q * Y).sum(0) / (Q * Q).sum(0); s = np.sqrt(((Y - p * Q) ** 2).sum(0) / (n - 2) / (Q * Q).sum(0)); SEUL = (abs(p / s) > 2.0129).mean()
print(f"si seule la variable expliquée est regroupée (dépendance 0,7) : {100 * SEUL:.1f} % des cas")
zu = u - u.mean(); print(f"Moran de l'urbanisation : {zu @ W @ zu / (zu @ zu):.3f}")
