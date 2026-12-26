"""ECO3, chapitre 9 : le GNS, tout à la fois. NumPy seul, une minute environ.
   Depuis la racine du dépôt :  python volumes/ECO3/code/09.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=2, suppress=True)

print("1. Trois villages d'une même zone, chacun voisin de toute la zone (exemple inventé)"); M3 = np.full((3, 3), 1 / 3); x3 = np.array([0., 1, 2]); ZONE = {}
for r, t in ((0, 3), (.5, -1.5), (-.5, 7.5)): ZONE[r] = np.linalg.solve(np.eye(3) - r * M3, 6 * x3 + t * M3 @ x3); print(f"rho {r:>4}, beta 6, theta {t:>4} : y = {ZONE[r]}")

D, N = "donnees/", 48
def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T = lire("algerie/wilayas_2008.csv"); code, nom = [r["code"] for r in T], [r["wilaya"] for r in T]
pop, urb, ana = (np.array([float(r[k]) for r in T]) for k in ("population", "urbanisation", "analphabetisme"))
C = np.zeros((N, N))
for r in lire("algerie/contiguite_48.csv"): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); I = np.eye(N); X = np.column_stack([np.ones(N), urb / 10, ana / 10])
ind = np.log(1000 * np.array([float(r["emploi"]) for r in lire("pme/industrie_2014.csv")]) / pop)
pme = np.log(1000 * np.array([float(r["pme"]) for r in lire("pme/pme_48.csv") if r["periode"] == "2022-12"]) / pop)

# Les trois interrupteurs : rho (résultat), theta (caractéristiques), lambda (erreurs)
FAMILLE = {"linéaire": (0, 0, 0), "SLX": (0, 1, 0), "SAR": (1, 0, 0), "SEM": (0, 0, 1), "SDM": (1, 1, 0), "SDEM": (0, 1, 1), "SAC": (1, 0, 1), "GNS": (1, 1, 1)}
class Famille:
    """Estime n'importe quel modèle de la famille sur une grille de rho et de lambda, pour plusieurs cartes à la fois."""
    def __init__(s, W, X, G):
        s.W, s.n, s.G = W, len(W), G; s.om = np.linalg.eigvals(W).real; s.d = np.log(1 - np.outer(G, s.om)).sum(1); s.Z = {0: X, 1: np.column_stack([X, W @ X[:, 1:]])}; s.z = int(np.argmin(abs(G))); s.P = {}
        for t, Z in s.Z.items():
            for k, l in enumerate(G): A = np.eye(s.n) - l * W; q, r = np.linalg.qr(A @ Z); s.P[t, k] = (A - q @ (q.T @ A), np.linalg.solve(r, q.T @ A))
    def tranche(s, t, k, Y, T, R): P = s.P[t, k][0]; U, V = P @ Y, P @ T; g = s.G[R]; return s.d[k] + s.d[R][:, None] - s.n / 2 * np.log(((U * U).sum(0) - 2 * np.outer(g, (U * V).sum(0)) + np.outer(g * g, (V * V).sum(0))) / s.n)
    def plages(s, m): r, t, l = FAMILLE[m]; tout = np.arange(len(s.G)); return (tout if r else np.array([s.z])), t, (tout if l else np.array([s.z]))
    def ajuste(s, Y, m):
        """Vraisemblance, rho, lambda, coefficients : une colonne par carte."""
        Y = Y.reshape(s.n, -1); T = s.W @ Y; R, t, K = s.plages(m); j = np.arange(Y.shape[1]); b = np.full(len(j), -1e99); ir, il = np.zeros(len(j), int), np.zeros(len(j), int)
        for k in K: L = s.tranche(t, k, Y, T, R); q = L.argmax(0); v = L[q, j]; w = v > b; b[w], ir[w], il[w] = v[w], R[q[w]], k
        B = np.zeros((s.Z[t].shape[1], len(j)))
        for k in np.unique(il): c = il == k; B[:, c] = s.P[t, k][1] @ (Y[:, c] - s.G[ir[c]] * T[:, c])
        return b, s.G[ir], s.G[il], B
    def effets(s, r, B, k=2):
        """Effets direct, indirect et total de la variable k."""
        b, t = B[k], B[k + 2] if len(B) > 3 else 0 * B[k]; v = 1 / (1 - np.multiply.outer(r, s.om)); d = b * v.mean(-1) + t * (s.om * v).mean(-1); T = (b + t) / (1 - r); return np.array([d, T - d, T])
    def profil(s, y, m):
        """Pour chaque couple (rho, lambda) : vraisemblance, theta et effet total de l'analphabétisme."""
        R, t, K = s.plages(m); y = y[:, None]; T = s.W @ y; o = []
        for k in K:
            L = s.tranche(t, k, y, T, R)[:, 0]; B = s.P[t, k][1] @ (y - s.G[R] * T); e = s.effets(s.G[R], B); o += [(L[i], s.G[R[i]], s.G[k], B[4, i] if t else 0, e[1, i], e[2, i]) for i in range(len(R))]
        return np.array(o)
G = np.round(np.arange(-1.4, .961, .02), 2); F = Famille(W, X, G); cst = N * (math.log(2 * math.pi) + 1)
def nbp(m): r, t, l = FAMILLE[m]; return 4 + r + 2 * t + l
def cachee(y, m, g):
    """Prévoit chaque wilaya avec un modèle estimé sur les 47 autres."""
    r_, t, l_ = FAMILLE[m]; Z = F.Z[t]; best = np.full(N, -1e99); p = np.zeros(N)
    for r in g if r_ else [0.]:
        for l in g if l_ else [0.]:
            H = (I - l * W) @ (I - r * W); Q = H.T @ H; ld = 2 * (np.log(1 - r * F.om).sum() + np.log(1 - l * F.om).sum()); Mz = np.linalg.solve(I - r * W, Z)
            for i in range(N):
                o = np.arange(N) != i; q = Q[i, i]; K = Q[np.ix_(o, o)] - np.outer(Q[o, i], Q[i, o]) / q; A = Mz[o]; KA = K @ A; b = np.linalg.solve(A.T @ KA, KA.T @ y[o]); e = y[o] - A @ b; v = .5 * (ld - math.log(q)) - 47 / 2 * math.log(e @ K @ e / 47)
                if v > best[i]: best[i] = v; p[i] = Mz[i] @ b - Q[i, o] @ e / q
    return p
print("\n2. Les huit modèles : ajustement, prévision d'une wilaya cachée, effet total de l'analphabétisme"); RES, PREV = {}, {}
for n, y in (("pme", pme), ("ind", ind)):
    print(f"   {n}")
    for m in FAMILLE:
        L, r, l, B = F.ajuste(y, m); k = nbp(m); a = 2 * k - 2 * L[0] + cst; P = F.profil(y, m); ok = P[P[:, 0] > L[0] - 1.92]; e = F.effets(r, B)[:, 0]; PREV[n, m] = cachee(y, m, np.linspace(-1.2, .9, 22 if m in ("SAC", "GNS") else 85)); eqm = 100 * (math.exp(math.sqrt(((y - PREV[n, m]) ** 2).mean())) - 1)
        RES[n, m] = dict(L=L[0], k=k, r=r[0], l=l[0], aic=a, aicc=a + 2 * k * (k + 1) / (N - k - 1), eqm=eqm, e=e, zr=(ok[:, 1].min(), ok[:, 1].max()), zl=(ok[:, 2].min(), ok[:, 2].max()), zt=(ok[:, 3].min(), ok[:, 3].max()), zi=(ok[:, 4].min(), ok[:, 4].max()), zT=(ok[:, 5].min(), ok[:, 5].max()), t=B[4, 0] if len(B) > 3 else 0); q = RES[n, m]
        print(f"      {m:<8} {k} paramètres ; rho {q['r']:5.2f} [{q['zr'][0]:.2f} ; {q['zr'][1]:.2f}], lambda {q['l']:5.2f} [{q['zl'][0]:.2f} ; {q['zl'][1]:.2f}] ; theta {q['t']:5.2f} [{q['zt'][0]:.2f} ; {q['zt'][1]:.2f}] ; AIC {a:.1f}, corrigé {q['aicc']:.1f} ; erreur de prévision {eqm:.1f} % ; indirect {e[1]:.2f}, total {e[2]:.2f} [{q['zT'][0]:.2f} ; {q['zT'][1]:.2f}]")
    c = np.array([RES[n, m]["aicc"] for m in FAMILLE]); w = np.exp(-(c - c.min()) / 2); w /= w.sum(); RES[n, "poids"] = w; RES[n, "moyen"] = float(w @ [RES[n, m]["e"][2] for m in FAMILLE]); print("      poids : " + ", ".join(f"{m} {100 * v:.0f} %" for m, v in zip(FAMILLE, w)) + f" ; total moyen {RES[n, 'moyen']:.2f}")

Z = np.exp(np.array([PREV["pme", m] for m in FAMILLE])); ECART = Z.max(0) / Z.min(0); q = np.argsort(-ECART); print(f"   désaccord des huit prévisions (la plus haute sur la plus basse, PME) : médiane {np.median(ECART):.2f} ; " + ", ".join(f"{nom[i]} {ECART[i]:.2f}" for i in q[:4]) + " ; plus faible : " + ", ".join(f"{nom[i]} {ECART[i]:.2f}" for i in q[-2:]))
print("\n3. Quand le GNS est vrai : rho = 0,4, theta = -0,3, lambda = 0,3"); h = np.random.default_rng(99); VRAI = {}
def damier(c):
    k = np.arange(c * c).reshape(c, c); K = np.zeros((c * c, c * c))
    for a, b in ((k[:, 1:], k[:, :-1]), (k[1:], k[:-1])): K[a.ravel(), b.ravel()] = K[b.ravel(), a.ravel()] = 1
    K /= K.sum(1, keepdims=True); x = np.linalg.solve(np.eye(c * c) - .6 * K, h.normal(size=(c * c, 2))); x = (x - x.mean(0)) / x.std(0) * X[:, 1:].std(0) + X[:, 1:].mean(0); return K, np.column_stack([np.ones(c * c), x])
for n, Q, S in ((48, F, 2000), (484, Famille(*damier(22), np.round(np.arange(-.96, .961, .04), 2)), 500)):
    J = np.eye(n); b = np.array([0, -.05, -.6, -.1, -.3]); vrai = Q.effets(np.array([.4]), b[:, None])[:, 0]; Y = np.linalg.solve(J - .4 * Q.W, (Q.Z[1] @ b)[:, None] + np.linalg.solve(J - .3 * Q.W, .4 * h.normal(size=(n, S)))); best = []
    for m in FAMILLE: L, r, l, B = Q.ajuste(Y, m); e = Q.effets(r, B); k = nbp(m); best.append(2 * k - 2 * L + 2 * k * (k + 1) / (n - k - 1)); VRAI[n, m] = (np.median(e[1]), np.median(abs(e[1] - vrai[1])), np.median(e[2]), np.median(abs(e[2] - vrai[2])), r.std(), l.std()); print(f"   {n:>3} territoires, {m:<8} : indirect {VRAI[n, m][0]:.2f} (vrai {vrai[1]:.2f}), écart courant {VRAI[n, m][1]:.2f} ; total {VRAI[n, m][2]:.2f} (vrai {vrai[2]:.2f}), écart courant {VRAI[n, m][3]:.2f} ; dispersion de rho {r.std():.2f}, de lambda {l.std():.2f}")
    j = np.array(best).argmin(0); VRAI[n, "choix"] = 100 * np.bincount(j, minlength=8) / S; VRAI[n, "vrai"] = vrai; print("       choisi par l'AIC corrigé : " + ", ".join(f"{m} {v:.0f} %" for m, v in zip(FAMILLE, VRAI[n, "choix"])))
