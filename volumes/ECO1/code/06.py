"""ECO1, chapitre 6 : identifier un effet de voisinage. NumPy seul.
   Depuis la racine du dépôt :  python volumes/ECO1/code/06.py"""
import csv
import numpy as np
np.set_printoptions(precision=3, suppress=True)

print("1. Trois villes : effet d'une hausse de x de 1 en A, selon l'histoire racontée (exemple inventé)")
GR, RO = np.full((3, 3), 1 / 3), np.array([[0, 1, 0], [.5, 0, .5], [0, 1, 0]]); effet = lambda W, b, t, r: np.linalg.solve(np.eye(3) - r * W, b * np.eye(3) + t * W)[:, 0]; HIST = {}
for n, t, r in (("histoire 1 : theta = 3, rho = 0,5", 3, .5), ("histoire 2 : theta = 12, rho = 0", 12, 0), ("histoire 3 : theta = 7,5, rho = 0,25", 7.5, .25)): HIST[n[:10]] = (effet(GR, 6, t, r), effet(RO, 6, t, r)); print(f"{n:<38} groupe {HIST[n[:10]][0]}   route {HIST[n[:10]][1]}")

D, N = "donnees/", 48; lire = lambda f: list(csv.DictReader(open(D + f, encoding="utf8"))); code = [r["code"] for r in lire("algerie/wilayas_2008.csv")]; C = np.zeros((N, N))
for r in lire("algerie/contiguite_48.csv"): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); AN = list(range(2003, 2023)); P = np.zeros((20, N))
for r in lire("pme/pme_48.csv"):
    if r["periode"].endswith("12"): P[int(r["periode"][:4]) - 2003, code.index(r["code"])] = int(r["pme"])
g = 100 * np.diff(np.log(P), axis=0)                       # ligne 0 : croissance de 2004, ligne 18 : croissance de 2022

def centre(a, effets, m):
    """Retire la moyenne générale, puis les moyennes d'année et de wilaya demandées, sur les cases retenues par m."""
    a = np.where(m, a, 0.); a = np.where(m, a - a[m].mean(), 0)
    for _ in range(80 if not m.all() else 2):
        if "w" in effets: a = np.where(m, a - a.sum(0) / m.sum(0), 0)
        if "a" in effets: a = np.where(m, a - (a.sum(1) / m.sum(1))[:, None], 0)
    return a
def regression(y, Xs, effets, m=None):
    """Pentes, et écarts-types groupés par wilaya."""
    m = np.ones_like(y, bool) if m is None else m; y_, X = centre(y, effets, m), np.stack([centre(x, effets, m) for x in Xs], -1); A = np.linalg.inv(np.einsum("tik,til->kl", X, X)); b = A @ np.einsum("tik,ti->k", X, y_); e = y_ - X @ b
    u = np.einsum("tik,ti->ik", X, e); return b, np.sqrt(np.diag(A @ (u.T @ u) @ A) * N / (N - 1))

print("\n2. Ma croissance expliquée par celle de mes voisines l'année d'avant, 48 wilayas, 2005 à 2022"); h = np.random.default_rng(6); B = 4999; SPEC = {"rien": "", "effets d'année": "a", "effets d'année et de wilaya": "aw"}; RES, FAUX = {}, {}; v = g @ W.T; PERM = [h.permutation(N) for _ in range(B)]
for n, f in SPEC.items():
    b, s = regression(g[1:], [v[:-1]], f); y_ = centre(g[1:], f, np.ones((18, N), bool)); G = g[:-1]; q = np.empty(B)
    for k, p in enumerate(PERM): x = centre(G @ W[np.ix_(p, p)].T, f, np.ones((18, N), bool)); q[k] = (x * y_).sum() / (x * x).sum()
    RES[n] = (b[0], s[0], q.mean(), (1 + (q >= b[0]).sum()) / (B + 1)); FAUX[n] = q; print(f"{n:<30} vraies voisines {b[0]:.3f} ({s[0]:.3f}) ; fausses voisines : moyenne {q.mean():.3f}, p = {RES[n][3]:.4f}")

print("\n3. Le test du futur : mes voisines de l'an dernier, et celles de l'an prochain"); FUT = {}
for n, f in SPEC.items(): b, s = regression(g[1:-1], [v[:-2], v[2:]], f); FUT[n] = (*b, *s); print(f"{n:<30} passé {b[0]:.3f} ({s[0]:.3f})   futur {b[1]:.3f} ({s[1]:.3f})")

print("\n4. Robustesse, avec effets d'année et de wilaya"); ROB = {}; ok = np.ones_like(g, bool)
for w in ("11", "45"): ok[2015 - 2004, code.index(w)] = False
ecart = np.abs(g - np.median(g, 1, keepdims=True)) > 12; print("cases à plus de 12 points de la médiane de l'année :", int(ecart.sum()))
for n, m in (("sans les deux ruptures de 2015", ok), ("sans les cases extrêmes", ~ecart)):
    a = m[1:] & m[:-1]; c = m[1:-1] & m[:-2] & m[2:]; r1, r2 = regression(g[1:], [v[:-1]], "aw", a), regression(g[1:-1], [v[:-2], v[2:]], "aw", c); ROB[n] = (r1[0][0], r1[1][0], *r2[0], *r2[1]); print(f"{n:<34} passé seul {r1[0][0]:.3f} ({r1[1][0]:.3f}) ; passé {r2[0][0]:.3f}, futur {r2[0][1]:.3f} ({r2[1][1]:.3f})")

print("\n5. Quatre mondes simulés, 2 000 panels chacun ; effets d'année et de wilaya ; dispersion entre parenthèses")
def quatre(H):
    """Pente des voisines l'an dernier, la même année, l'an prochain, puis l'an dernier à passé propre égal."""
    w = H @ W.T; return np.array([regression(H[1:], [w[:-1]], "aw")[0][0], regression(H, [w], "aw")[0][0], regression(H[:-1], [w[1:]], "aw")[0][0], regression(H[1:], [w[:-1], H[:-1]], "aw")[0][0]])
def monde(influence, propre, duree, voisins, bruit):
    x, u, H = np.zeros(N), np.zeros(N), []; Q = np.linalg.inv(np.eye(N) - voisins * W)
    for t in range(49):
        if influence is not None: x = influence * W @ x + propre * x + h.normal(size=N)
        else: u = duree * u + Q @ h.normal(size=N); x = u + bruit * h.normal(size=N)
        H.append(x)
    return quatre(np.array(H[30:]))
SIM = {}; DON = quatre(g); print(f"{'':<36}{'an dernier':>13} {'même année':>13} {'an prochain':>13} {'passé égal':>13}"); print(f"{'les 48 wilayas':<36}" + "".join(f"{b:>8.2f}      " for b in DON))
for n, q in (("rien", (0, 0, 0, 0, 0)), ("influence (0,2)", (.2, .2, 0, 0, 0)), ("choc régional durable", (None, 0, .5, .5, 0)), ("choc régional durable, mal mesuré", (None, 0, .9, .4, 3))):
    R = np.array([monde(*q) for _ in range(2000)]); SIM[n] = (R.mean(0), R.std(0)); print(f"{n:<36}" + "".join(f"{b:>8.2f} ({c:.2f})" for b, c in zip(*SIM[n])))
