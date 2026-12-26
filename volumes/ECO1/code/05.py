"""ECO1, chapitre 5 : ce que la dépendance fait aux moindres carrés. NumPy seul.
   Depuis la racine du dépôt :  python volumes/ECO1/code/05.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=3, suppress=True)

print("1. Six villes autour d'un lac : y = 10 + 2 x + 3 Wx, sans aucune erreur (exemple inventé)")
W6 = np.zeros((6, 6))
for i in range(6): W6[i, (i + 1) % 6] = W6[i, (i - 1) % 6] = .5
LAC = {}
for nom, x in (("regroupées", [1, 1, 1, -1, -1, -1]), ("alternées", [1, -1, 1, -1, 1, -1])):
    x = np.array(x, float); y6 = 10 + 2 * x + 3 * W6 @ x; b = x @ y6 / (x @ x); e = y6 - 10 - b * x; LAC[nom] = (W6 @ x, y6, b, x @ W6 @ x / (x @ x), e); print(f"{nom:<11} Wx = {W6 @ x}  y = {y6}  pente ordinaire = {b:.0f}, au lieu de 2")

def mco(X, y): A = np.linalg.inv(X.T @ X); b = A @ X.T @ y; e = y - X @ b; return b, np.sqrt(e @ e / (len(y) - X.shape[1]) * np.diag(A)), e
def conley(X, e, K): A = np.linalg.inv(X.T @ X); return np.sqrt(np.diag(A @ X.T @ (np.outer(e, e) * K) @ X @ A))
D_, n = "donnees/", 48; lire = lambda f: list(csv.DictReader(open(D_ + f, encoding="utf8"))); t = lire("algerie/wilayas_2008.csv"); code = [r["code"] for r in t]; C = np.zeros((n, n))
for r in lire("algerie/contiguite_48.csv"): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); I = np.eye(n); om = np.linalg.eigvals(W).real; un = np.ones(n); pop, urb, ana = (np.array([float(r[v]) for r in t]) for v in ("population", "urbanisation", "analphabetisme"))
P = {a: np.array([float(r["pme"]) for r in lire("pme/pme_48.csv") if r["periode"] == a]) for a in ("2003-12", "2022-12")}
g = 100 * np.log(P["2022-12"] / P["2003-12"]) / 19; d0 = np.log(1000 * P["2003-12"] / pop)
la, lo = (np.radians([float(r[v]) for r in lire("algerie/points_48.csv")]) for v in ("lat_ville", "lon_ville")); KM = 6371 * np.arccos(np.clip(np.sin(la)[:, None] * np.sin(la) + np.cos(la)[:, None] * np.cos(la) * np.cos(lo[:, None] - lo), -1, 1)); np.fill_diagonal(KM, 0); K = np.clip(1 - KM / 300, 0, None)

def erreurs_spatiales(X, y):
    def en(l): A = I - l * W; b, _, e = mco(A @ X, A @ y); return -n / 2 * (math.log(2 * math.pi * e @ e / n) + 1) + np.log(1 - l * om).sum(), l, b, np.sqrt(e @ e / n * np.diag(np.linalg.inv((A @ X).T @ A @ X)))
    G = np.linspace(-.95, .98, 97)
    for _ in range(4): k = int(np.argmax([en(l)[0] for l in G])); G = np.linspace(G[max(k - 1, 0)], G[min(k + 1, len(G) - 1)], 21)
    return max((en(l) for l in G), key=lambda q: q[0])
def moran(X, e):
    M = I - X @ np.linalg.inv(X.T @ X) @ X.T; A = M @ W; q = n - X.shape[1]; m = np.trace(A) / q; v = (np.trace(A @ M @ W.T) + np.trace(A @ A) + np.trace(A) ** 2) / (q * (q + 2)) - m * m; i = e @ W @ e / (e @ e); return i, (i - m) / math.sqrt(v)
a1 = lambda x: (x - x.mean()) @ W @ (x - x.mean()) / ((x - x.mean()) @ (x - x.mean()))

print("\n2. Croissance des PME de 2003 à 2022, en % par an, 48 wilayas"); X1, X2 = np.column_stack([un, d0]), np.column_stack([un, d0, ana]); R1, R2 = mco(X1, g), mco(X2, g)
print(f"densité seule : {R1[0][1]:.3f} ({R1[1][1]:.3f}), t = {R1[0][1] / R1[1][1]:.2f} ; Moran des résidus {moran(X1, R1[2])[0]:.3f}, z = {moran(X1, R1[2])[1]:.2f}")
pas = mco(X1, ana)[0][1]; print(f"variable omise : {R1[0][1]:.3f} = {R2[0][1]:.3f} + ({R2[0][2]:.3f}) x ({pas:.2f})"); S = erreurs_spatiales(X2, g); CO = conley(X2, R2[2], K); T2 = moran(X2, R2[2])
print(f"avec l'analphabétisme : R2 = {1 - R2[2] @ R2[2] / ((g - g.mean()) ** 2).sum():.2f}, Moran des résidus {T2[0]:.3f}, z = {T2[1]:.2f}"); print(f"{'':<34}{'densité 2003':>22} {'analphabétisme':>22}")
for q, b, s in (("moindres carrés", R2[0], R2[1]), ("mêmes pentes, écarts de Conley", R2[0], CO), (f"erreurs spatiales, l = {S[1]:.2f}", S[2], S[3])): print(f"{q:<34}" + "".join(f"{b[k]:>9.3f} ({s[k]:.3f}) t={b[k] / s[k]:>5.2f}" for k in (1, 2)))
print("regroupement des variables :", {k: round(float(a1(v)), 2) for k, v in (("densité 2003", d0), ("analphabétisme", ana), ("urbanisation", urb))})

print("\n3. Quatre mondes, 20 000 études chacun : vraie pente 1, variable tirée des wilayas"); h = np.random.default_rng(5); N = 20000; SIM = {}
print(f"{'':<32}{'pente moyenne':>14} {'dispersion vraie':>17} {'écart affiché':>14} {'erreur à 5 %':>13}")
for vn, v in (("urbanisation", urb), ("analphabétisme", ana)):
    x = (v - v.mean()) / v.std(); X = np.column_stack([un, x]); M = I - X @ np.linalg.inv(X.T @ X) @ X.T
    for m, l in (("aucune dépendance", 0), ("X oublié (1)", 1), ("y oublié (0,5)", .5), ("erreurs (0,5)", .5), ("erreurs (0,8)", .8)):
        E = h.normal(size=(n, N)); Q = np.linalg.inv(I - l * W) if m[0] in "ye" else I; Y = {"a": x[:, None] + E, "X": (x + l * W @ x)[:, None] + E, "y": Q @ (x[:, None] + E), "e": x[:, None] + Q @ E}[m[0]]
        b = x @ Y / n; s = np.sqrt(((M @ Y) ** 2).sum(0) / (n - 2) / n); SIM[vn, m] = (b.mean(), b.std(), s.mean(), 100 * (abs(b - 1) > 2.013 * s).mean()); print(f"{vn + ', ' + m:<32}" + "{:>14.2f} {:>17.3f} {:>14.3f} {:>12.1f}%".format(*SIM[vn, m]))

print("\n4. Les remèdes, quand les erreurs dépendent (analphabétisme) : erreur à 5 % et dispersion vraie"); x = (ana - ana.mean()) / ana.std(); X = np.column_stack([un, x]); A = np.linalg.inv(X.T @ X); H = A @ X.T; M = I - X @ H; REM = {}
Gr = np.linspace(-.9, .97, 94); J = np.array([np.log(1 - l * om).sum() for l in Gr])
for l in (.5, .8):
    Y = x[:, None] + np.linalg.solve(I - l * W, h.normal(size=(n, N))); E = M @ Y; b = H[1] @ Y; so = np.sqrt((E * E).sum(0) / (n - 2) * A[1, 1]); w = H[1][:, None] * E; sc = np.sqrt((w * (K @ w)).sum(0)); LL, BB, SS = [], [], []
    for q, j in zip(Gr, J): T = I - q * W; Z = T @ X; B = np.linalg.inv(Z.T @ Z); c = B @ Z.T @ T @ Y; e = T @ Y - Z @ c; s2 = (e * e).mean(0); LL.append(-n / 2 * np.log(s2) + j); BB.append(c[1]); SS.append(np.sqrt(s2 * B[1, 1]))
    k = np.argmax(LL, 0), np.arange(N); bs, ss = np.array(BB)[k], np.array(SS)[k]; f = lambda b, s, c: 100 * (abs(b - 1) > c * s).mean(); REM[l] = (f(b, so, 2.013), f(b, sc, 1.96), f(bs, ss, 1.96), b.std(), bs.std())
    print(f"dépendance {l} : ordinaire {REM[l][0]:.1f} %, Conley {REM[l][1]:.1f} %, erreurs spatiales {REM[l][2]:.1f} % ; dispersion {b.std():.3f} (moindres carrés), {bs.std():.3f} (erreurs spatiales)")
