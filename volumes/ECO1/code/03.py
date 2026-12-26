"""ECO1, chapitre 3 : trois canaux d'interaction (y, X, erreurs). NumPy seul.
   Depuis la racine du dépôt :  python volumes/ECO1/code/03.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=3, suppress=True)

print("1. Trois villes sur une route : A, B, C (exemple inventé). Effet propre 6, intensité 0,5")
W3 = np.array([[0, 1, 0], [.5, 0, .5], [0, 1, 0]]); I3 = np.eye(3); V3 = np.linalg.inv(I3 - .5 * W3)
print("(I - 0,5 W)^-1 =\n", V3); a = np.array([1, 0, 0])
CHOC = {"y": (6 * V3 @ a, 6 * V3 @ a), "X": (6 * a + 4 * W3 @ a, 6. * a), "erreurs": (6. * a, 6 * V3 @ a)}
for c, (dx, du) in CHOC.items(): print(f"canal {c:<8} x augmente de 1 en A : {dx}    choc imprévu de 6 en A : {du}")

P, n = "donnees/algerie/", 48; t = list(csv.DictReader(open(P + "wilayas_2008.csv", encoding="utf8"))); code = [r["code"] for r in t]; C = np.zeros((n, n))
for r in csv.DictReader(open(P + "contiguite_48.csv", encoding="utf8")): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); I = np.eye(n); y, u = (np.array([float(r[v]) for r in t]) for v in ("analphabetisme", "urbanisation")); zone = np.array([r["zone"] for r in t]); un = np.ones((n, 1))
D = np.column_stack([zone == z for z in ("Nord", "Hauts-Plateaux", "Sud")]).astype(float); om = np.linalg.eigvals(W).real

def ajuste(X, y, canal):
    """Maximum de vraisemblance (détaillé dans ECO3). canal : None, 'y' ou 'e'. Rend log-vraisemblance, intensité, coefficients."""
    def en(r):
        A = I - r * W; Y = A @ y if canal else y; Z = A @ X if canal == "e" else X; b = np.linalg.lstsq(Z, Y, rcond=None)[0]; s = ((Y - Z @ b) ** 2).mean()
        return -n / 2 * (math.log(2 * math.pi * s) + 1) + np.log(1 - r * om).sum(), r, b
    if not canal: return en(0.)
    g = np.linspace(-.95, .99, 98)
    for _ in range(5): k = int(np.argmax([en(r)[0] for r in g])); g = np.linspace(g[max(k - 1, 0)], g[min(k + 1, len(g) - 1)], 21)
    return max((en(r) for r in g), key=lambda q: q[0])

print("\n2. Analphabétisme et urbanisation, 48 wilayas, 2008"); RES = {}
for nom, B in (("sans zones", un), ("avec zones", D)):
    X, XW = np.column_stack([B, u]), np.column_stack([B, u, W @ u]); print(f"{nom:<22}{'log-vrais.':>10} {'AIC':>7} {'intensité':>10} {'pente':>8} {'voisins':>8} {'effet total':>12}")
    for m, Z, c in (("aucun canal (MCO)", X, None), ("X (SLX)", XW, None), ("y (SAR)", X, "y"), ("erreurs (SEM)", X, "e"), ("y et X (SDM)", XW, "y")):
        L, r, b = ajuste(Z, y, c); k = Z.shape[1] + 1 + (c is not None); q = B.shape[1]; th = b[q + 1] if Z is XW else 0; tot = (b[q] + th) / (1 - r if c == "y" else 1); RES[nom, m] = (L, 2 * k - 2 * L, r, b[q], th, tot)
        print(f"  {m:<20}{L:>10.2f} {2 * k - 2 * L:>7.1f} {r:>10.3f} {b[q]:>8.3f} {th:>8.3f} {tot:>12.3f}")
p1 = lambda x: math.erfc(math.sqrt(max(x, 0) / 2)); L = lambda m: RES["sans zones", m][0]; TEST = {}
for t1, a_, b_ in (("canal y utile ?", "aucun canal (MCO)", "y (SAR)"), ("canal X utile ?", "aucun canal (MCO)", "X (SLX)"), ("canal erreurs utile ?", "aucun canal (MCO)", "erreurs (SEM)"), ("y seul suffit-il ?", "y (SAR)", "y et X (SDM)"), ("erreurs seules suffisent-elles ?", "erreurs (SEM)", "y et X (SDM)")):
    q = 2 * (L(b_) - L(a_)); TEST[t1] = (q, p1(q)); print(f"{t1:<34} rapport de vraisemblance {q:5.2f}, p = {p1(q):.3f}")

print("\n3. Dix points d'urbanisation en plus à Djelfa : effet prévu sur l'analphabétisme, en points")
k = code.index("17"); choc = 10 * I[k]; r, s, e = (RES["sans zones", m] for m in ("y (SAR)", "X (SLX)", "erreurs (SEM)")); V = np.linalg.inv(I - r[2] * W); vois = C[k] > 0; ailleurs = ~vois & (np.arange(n) != k)
EFF = {"y": r[3] * V @ choc, "X": s[3] * choc + s[4] * W @ choc, "erreurs": e[3] * choc}
for c, v in EFF.items(): print(f"canal {c:<8} Djelfa {v[k]:.2f} ; {vois.sum()} voisines, en moyenne {v[vois].mean():.3f} ; ailleurs {v[ailleurs].mean():.4f}")
IMP = (r[3] * np.trace(V) / n, r[3] / (1 - r[2])); print(f"canal y, effets moyens : direct {IMP[0]:.3f}, total {IMP[1]:.3f}, indirect {IMP[1] - IMP[0]:.3f}")

print("\n4. Quel canal le meilleur ajustement désigne-t-il ? 2 000 cartes simulées par canal, 48 wilayas (en %)")
h = np.random.default_rng(3); x = (u - u.mean()) / u.std(); X, XW = np.column_stack([un, x]), np.column_stack([un, x, W @ x]); G = np.linalg.inv(I - .5 * W); R = np.linspace(-.9, .98, 95); J = [np.log(1 - v * om).sum() for v in R]
def vrais(Q, X, canal):
    best = np.full(Q.shape[1], -np.inf)
    for v, j in zip(R if canal else [0.], J if canal else [0.]):
        A = I - v * W; Z = A @ X if canal == "e" else X; E = A @ Q; E = E - Z @ (np.linalg.pinv(Z) @ E); best = np.maximum(best, -n / 2 * np.log((E * E).mean(0)) + j)
    return best
SIM = {}; print(f"{'vrai canal':<12} {'choisit y':>10} {'choisit X':>10} {'choisit erreurs':>16}"); N = 2000
for c, Q in (("y", G @ (x[:, None] + h.normal(size=(n, N)))), ("X", (x + W @ x)[:, None] + h.normal(size=(n, N))), ("erreurs", x[:, None] + G @ h.normal(size=(n, N)))):
    g = np.argmax([vrais(Q, X, "y"), vrais(Q, XW, None), vrais(Q, X, "e")], 0); SIM[c] = 100 * np.bincount(g, minlength=3) / N; print(f"{c:<12} {SIM[c][0]:>10.0f} {SIM[c][1]:>10.0f} {SIM[c][2]:>16.0f}")
