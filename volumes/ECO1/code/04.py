"""ECO1, chapitre 4 : simultanéité, mon voisin dépend aussi de moi. NumPy seul.
   Depuis la racine du dépôt :  python volumes/ECO1/code/04.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=3, suppress=True)

print("1. Deux communes : yA = 3 + 0,5 yB et yB = 6 + 0,5 yA (exemple inventé)")
A2 = np.array([[1, -.5], [-.5, 1]]); print("équilibre :", np.linalg.solve(A2, [3, 6]), "  après un choc de 3 en A :", np.linalg.solve(A2, [6, 6]))
a, b = 8., 10.; TOURS = []
for _ in range(5): a = 6 + .5 * b; b = 6 + .5 * a; TOURS.append((a, b))
print("ajustement, tour par tour :", TOURS)

print("\n2. Un million de paires de communes, sans constante, intensité 0,5")
h = np.random.default_rng(4); E = h.normal(size=(2, 1_000_000)); r = .5; yA, yB = (E[0] + r * E[1]) / (1 - r * r), (E[1] + r * E[0]) / (1 - r * r); pente = (yA @ yB) / (yB @ yB); c = 2 * (yA @ yB) / (yA @ yA + yB @ yB)
print(f"pente ordinaire {pente:.3f} (théorie {2 * r / (1 + r * r):.3f}) ; covariance entre yB et l'erreur de A {np.mean(yB * E[0]):.3f} (théorie {r / (1 - r * r):.3f}) ; intensité retrouvée par le maximum de vraisemblance {(1 - math.sqrt(1 - c * c)) / c:.3f}")

def mco(Z, y): b = np.linalg.solve(Z.T @ Z, Z.T @ y); e = y - Z @ b; return b, np.sqrt(e @ e / (len(y) - Z.shape[1]) * np.diag(np.linalg.inv(Z.T @ Z))), e
def deux_etapes(Z, H, y):
    """Doubles moindres carrés : Z contient Wy, H contient les instruments."""
    F = H @ np.linalg.lstsq(H, Z, rcond=None)[0]; b = np.linalg.solve(F.T @ F, F.T @ y); e = y - Z @ b; return b, np.sqrt(e @ e / (len(y) - Z.shape[1]) * np.diag(np.linalg.inv(F.T @ F)))
def profil(X, y, W, om, R):
    """Pour chaque intensité de R : critère des moindres carrés, puis log-vraisemblance (le même plus log det)."""
    f0, f1 = mco(X, y)[2], mco(X, W @ y)[2]; n = len(y); m = np.array([-n / 2 * math.log(((f0 - r * f1) ** 2).sum() / n) for r in R]); return m, m + np.array([np.log(1 - r * om).sum() for r in R])

print("\n3. Analphabétisme, urbanisation et voisines, 48 wilayas, 2008")
P, n = "donnees/algerie/", 48; t = list(csv.DictReader(open(P + "wilayas_2008.csv", encoding="utf8"))); code = [r["code"] for r in t]; C = np.zeros((n, n))
for q in csv.DictReader(open(P + "contiguite_48.csv", encoding="utf8")): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); y, u = (np.array([float(q[v]) for q in t]) for v in ("analphabetisme", "urbanisation")); X = np.column_stack([np.ones(n), u]); Z = np.column_stack([W @ y, X]); H = np.column_stack([X, W @ u, W @ W @ u]); om = np.linalg.eigvals(W).real
R = np.linspace(-.5, .98, 14801); m, L = profil(X, y, W, om, R); r = R[L.argmax()]; k = L.argmax(); se = 1 / math.sqrt(-(L[k - 200] - 2 * L[k] + L[k + 200]) / (R[k + 200] - R[k]) ** 2)
EST = {"moindres carrés": tuple(v[:2] for v in mco(Z, y)[:2]) , "deux étapes": tuple(v[:2] for v in deux_etapes(Z, H, y))}; EST = {q: (v[0][0], v[1][0], mco(Z, y)[0][2] if q[0] == "m" else deux_etapes(Z, H, y)[0][2]) for q, v in EST.items()}
EST["vraisemblance"] = (r, se, mco(X, y - r * W @ y)[0][1])
print(f"{'méthode':<18}{'intensité':>10} {'écart-type':>11} {'pente':>8} {'effet total':>12}")
for q, (r_, s_, b_) in EST.items(): print(f"{q:<18}{r_:>10.3f} {s_:>11.3f} {b_:>8.3f} {b_ / (1 - r_):>12.3f}")
e0, e1 = mco(X, W @ y)[2], mco(H, W @ y)[2]; F = ((e0 @ e0 - e1 @ e1) / 2) / (e1 @ e1 / (n - 4)); print(f"force des instruments : F = {F:.2f} (on demande souvent plus de 10)")

print("\n4. Plus de données guérissent-elles ? Grilles carrées simulées, vraie intensité 0,5, effet propre 1"); TAILLE = {}
def grille(c):
    n = c * c; W = np.zeros((n, n))
    for i in range(c):
        for j in range(c):
            for a, b in ((i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)):
                if 0 <= a < c and 0 <= b < c: W[i * c + j, a * c + b] = 1
    return W / W.sum(1, keepdims=True)
print(f"{'territoires':>11} {'moindres carrés':>16} {'deux étapes':>12} {'vraisemblance':>14}   (intensité médiane sur 1 000 cartes)")
for c in (7, 14, 28):
    G = grille(c); N = c * c; x = h.normal(size=N); X_ = np.column_stack([np.ones(N), x]); Q = np.linalg.solve(np.eye(N) - .5 * G, x[:, None] + h.normal(size=(N, 1000))); res = lambda A: A - X_ @ np.linalg.lstsq(X_, A, rcond=None)[0]
    f0, f1 = res(Q), res(G @ Q); aa, ab, bb = (f0 * f0).sum(0), (f0 * f1).sum(0), (f1 * f1).sum(0); g = np.linspace(-.6, .95, 311); w = np.linalg.eigvals(G).real; J = np.array([np.log(1 - v * w).sum() for v in g])
    mv = g[np.argmax([-N / 2 * np.log(aa - 2 * v * ab + v * v * bb) + d for v, d in zip(g, J)], 0)]; K = res(np.column_stack([G @ x, G @ G @ x])); fh = K @ np.linalg.lstsq(K, f1, rcond=None)[0]
    TAILLE[N] = tuple(np.median(v) for v in (ab / bb, (fh * f0).sum(0) / (fh * f1).sum(0), mv)); print(f"{N:>11} {TAILLE[N][0]:>16.3f} {TAILLE[N][1]:>12.3f} {TAILLE[N][2]:>14.3f}")
