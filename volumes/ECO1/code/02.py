"""ECO1, chapitre 2 : dépendance et hétérogénéité spatiales. NumPy seul.
   Depuis la racine du dépôt :  python volumes/ECO1/code/02.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=3, suppress=True)

def mco(X, y):
    b = np.linalg.solve(X.T @ X, X.T @ y); e = y - X @ b; s2 = e @ e / (len(y) - X.shape[1]); return b, np.sqrt(s2 * np.diag(np.linalg.inv(X.T @ X))), e
def moran(W, e): return e @ W @ e / (e @ e)                             # W normalisée par ligne, e de moyenne nulle
def outils(X, W):
    """Ce qu'il faut pour le test de Moran des résidus (chapitre 1) : M, moyenne et écart-type de l'indice."""
    n, k = X.shape; M = np.eye(n) - X @ np.linalg.inv(X.T @ X) @ X.T; A = M @ W; m = np.trace(A) / (n - k)
    return M, m, math.sqrt((np.trace(A @ M @ W.T) + np.trace(A @ A) + np.trace(A) ** 2) / ((n - k) * (n - k + 2)) - m * m)
def p_fisher(f, a, b):
    """P(F > f) pour la loi de Fisher à a et b degrés de liberté, par intégration numérique (a pair ou impair, a >= 2)."""
    x = np.linspace(a * f / (a * f + b), 1, 200001); d = x ** (a / 2 - 1) * (1 - x) ** (b / 2 - 1); return ((d[1:] + d[:-1]) / 2).sum() * (x[1] - x[0]) * math.exp(math.lgamma((a + b) / 2) - math.lgamma(a / 2) - math.lgamma(b / 2))

print("1. Six villes sur une route, deux régions (exemple inventé)")
y6 = np.array([3, 5, 4, 10, 9, 11.]); W6 = np.zeros((6, 6))
for i in range(5): W6[i, i + 1] = W6[i + 1, i] = 1
W6 /= W6.sum(1, keepdims=True); z6 = y6 - y6.mean(); m6 = np.repeat([y6[:3].mean(), y6[3:].mean()], 3); e6 = y6 - m6
print("Moran de y :", round(moran(W6, z6), 3), "  après retrait des moyennes de région :", round(moran(W6, e6), 3)); print("dispersion : totale", z6 @ z6, "= entre", ((m6 - y6.mean()) ** 2).sum(), "+ dans", e6 @ e6)

print("\n2. Les 48 wilayas, analphabétisme en 2008")
P, n = "donnees/algerie/", 48; t = list(csv.DictReader(open(P + "wilayas_2008.csv", encoding="utf8"))); code = [r["code"] for r in t]; C = np.zeros((n, n))
for r in csv.DictReader(open(P + "contiguite_48.csv", encoding="utf8")): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); y, u = (np.array([float(r[v]) for r in t]) for v in ("analphabetisme", "urbanisation")); zone = np.array([r["zone"] for r in t]); NZ = ["Nord", "Hauts-Plateaux", "Sud"]; ou = [np.flatnonzero(zone == z) for z in NZ]
D = np.column_stack([zone == z for z in NZ]).astype(float); un = np.ones((n, 1)); z = y - y.mean(); by, _, e = mco(D, y); part = 1 - e @ e / (z @ z)
print("moyennes par zone :", dict(zip(NZ, by.round(1).tolist())), f"; part de la dispersion entre zones : {part:.3f} ; F(2, 45) = {part / 2 / ((1 - part) / 45):.2f}, p = {p_fisher(part / 2 / ((1 - part) / 45), 2, 45):.4f}")
h = np.random.default_rng(2); B = 9999; IT, IZ, IR = np.empty(B), np.empty(B), np.empty(B); Iy, Ie = moran(W, z), moran(W, e)
for b in range(B):
    IT[b] = moran(W, h.permutation(z)); q = z.copy()
    for k in ou: q[k] = h.permutation(q[k])
    IZ[b] = moran(W, q); IR[b] = moran(W, q - D @ mco(D, q)[0])
p = lambda S, I: (1 + (S >= I - 1e-12).sum()) / (B + 1); PERM = dict(Iy=Iy, Ie=Ie, partout=(IT.mean(), p(IT, Iy)), zones=(IZ.mean(), p(IZ, Iy)), reste=p(IR, Ie))
print(f"Moran de y : {Iy:.3f}. Mélange dans tout le pays : moyenne {IT.mean():.3f}, p = {p(IT, Iy):.4f}. Mélange à l'intérieur des zones : moyenne {IZ.mean():.3f}, p = {p(IZ, Iy):.4f}")
print(f"Moran après retrait des moyennes de zone : {Ie:.3f}, p = {p(IR, Ie):.4f}")

print("\n3. La pente de l'urbanisation est-elle la même partout ?")
X0, X1, X2 = np.column_stack([un, u]), np.column_stack([D, u]), np.column_stack([D, D * u[:, None]]); R = [mco(X, y) for X in (X0, X1, X2)]; S = [r[2] @ r[2] for r in R]
print("une seule pente :", R[0][0][1].round(3)); REG = {k: (R[2][0][i], R[2][0][3 + i], *mco(np.column_stack([np.ones(len(o)), u[o]]), y[o])[1]) for i, (k, o) in enumerate(zip(NZ, ou))}
for k, o in zip(NZ, ou): a, b, _, s = REG[k]; print(f"{k:<15} {len(o):2d} wilayas : constante {a:.1f}, pente {b:+.3f} (écart-type {s:.3f})")
F1, F2 = (S[0] - S[2]) / 4 / (S[2] / 42), (S[1] - S[2]) / 2 / (S[2] / 42); print(f"tout pareil partout ? F(4, 42) = {F1:.2f}, p = {p_fisher(F1, 4, 42):.2g} ; mêmes pentes ? F(2, 42) = {F2:.2f}, p = {p_fisher(F2, 2, 42):.3f}")
M, m, s = outils(X2, W); I2 = moran(W, R[2][2]); print(f"Moran des résidus du modèle par zone : {I2:.3f}, z = {(I2 - m) / s:.2f}")
v = R[1][2] ** 2; v /= v.mean(); ev = mco(D, v)[2]; LM = n * (1 - ev @ ev / ((v - 1) ** 2).sum()); print(f"variances égales entre zones ? LM = {LM:.2f}, p = {math.exp(-LM / 2):.2f}")

print("\n4. Quatre mondes simulés, 4 000 cartes chacun : dans combien de cas chaque test répond-il « oui » ? (en %)")
G = lambda r: np.linalg.inv(np.eye(n) - r * W); d = D @ np.array([-.6, 1.4, -.6]); T1, T2 = outils(un, W), outils(D, W); SIM = {}
print(f"{'':<38} Moran sur y   zones différentes   Moran après zones")
for nom, Q in (("ni l'un ni l'autre", h.normal(size=(n, 4000))), ("dépendance seule (0,7)", G(.7) @ h.normal(size=(n, 4000))), ("zones seules", d[:, None] + h.normal(size=(n, 4000))), ("zones et dépendance (0,5)", d[:, None] + G(.5) @ h.normal(size=(n, 4000)))):
    E1, E2 = T1[0] @ Q, T2[0] @ Q; z1, z2 = ((((E * (W @ E)).sum(0) / (E * E).sum(0)) - T[1]) / T[2] for E, T in ((E1, T1), (E2, T2))); f = ((E1 ** 2).sum(0) - (E2 ** 2).sum(0)) / 2 / ((E2 ** 2).sum(0) / 45)
    SIM[nom] = 100 * np.array([(z1 > 1.645).mean(), (f > 3.204).mean(), (z2 > 1.645).mean()]); print(f"{nom:<38} {SIM[nom][0]:8.1f} {SIM[nom][1]:16.1f} {SIM[nom][2]:19.1f}")
