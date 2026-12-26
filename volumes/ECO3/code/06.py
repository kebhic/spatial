"""ECO3, chapitre 6 : le SDM, le modèle de Durbin spatial. NumPy seul, dix secondes environ.
   Depuis la racine du dépôt :  python volumes/ECO3/code/06.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=2, suppress=True)

print("1. Quatre villages autour d'un lac, rho = 0,5 et beta = 6 (exemple inventé)"); LAC = {}
R4 = np.array([[0, .5, 0, .5], [.5, 0, .5, 0], [0, .5, 0, .5], [.5, 0, .5, 0]]); V4 = np.linalg.inv(np.eye(4) - .5 * R4)
for t in (-3, 0, 2): S = V4 @ (6 * np.eye(4) + t * R4); LAC[t] = (S[:, 0], np.trace(S) / 4, S.sum() / 4 - np.trace(S) / 4, S.sum() / 4); print(f"theta = {t:>2} : x augmente de 1 en A, y change de {S[:, 0]} ; direct {LAC[t][1]:.2f}, indirect {LAC[t][2]:.2f}, total {LAC[t][3]:.2f}")

D, N = "donnees/", 48
def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T = lire("algerie/wilayas_2008.csv"); code, nom = [r["code"] for r in T], [r["wilaya"] for r in T]
pop, urb, ana = (np.array([float(r[k]) for r in T]) for k in ("population", "urbanisation", "analphabetisme"))
C = np.zeros((N, N))
for r in lire("algerie/contiguite_48.csv"): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); I = np.eye(N); X = np.column_stack([np.ones(N), urb / 10, ana / 10])
ind = np.log(1000 * np.array([float(r["emploi"]) for r in lire("pme/industrie_2014.csv")]) / pop)
pme = np.log(1000 * np.array([float(r["pme"]) for r in lire("pme/pme_48.csv") if r["periode"] == "2022-12"]) / pop)

class Carte:
    """Une matrice W et tout ce qu'il faut pour estimer vite SAR, SDM et SEM."""
    def __init__(s, W, pas=194):
        s.W, s.n = W, len(W); s.om = np.linalg.eigvals(W).real; s.G = np.linspace(-.95, .98, pas); s.L = np.log(1 - np.outer(s.G, s.om)).sum(1)
    def pic(s, L):
        k = np.clip(L.argmax(0), 1, len(s.G) - 2); j = np.arange(L.shape[1]); a, b, c = L[k - 1, j], L[k, j], L[k + 1, j]; t = np.clip(.5 * (a - c) / (a - 2 * b + c), -1, 1); return b - .25 * (a - c) * t, s.G[k] + t * (s.G[1] - s.G[0])
    def sar(s, Y, Z):
        """Maximum de vraisemblance : vraisemblance, rho, coefficients, variance. Avec Z = (X, WX), c'est le SDM."""
        Y = Y.reshape(s.n, -1); P = np.linalg.pinv(Z); U, V = Y - Z @ (P @ Y), s.W @ Y; T = V; V = V - Z @ (P @ V); q = (U * U).sum(0) - 2 * np.outer(s.G, (U * V).sum(0)) + np.outer(s.G ** 2, (V * V).sum(0)); L, r = s.pic(s.L[:, None] - s.n / 2 * np.log(q / s.n)); B = P @ (Y - r * T); return L, r, B, ((Y - r * T - Z @ B) ** 2).mean(0)
    def sem(s, Y, X):
        """Vraisemblance maximale du SEM."""
        Y = Y.reshape(s.n, -1); L = []
        for l, d in zip(s.G[::4], s.L[::4]): A = np.eye(s.n) - l * s.W; Q = np.linalg.qr(A @ X)[0]; M = A @ Y; L.append(d - s.n / 2 * np.log(((M * M).sum(0) - ((Q.T @ M) ** 2).sum(0)) / s.n))
        return np.array(L).max(0)
    def mco(s, Y, Z): Y = Y.reshape(s.n, -1); B = np.linalg.pinv(Z) @ Y; return -s.n / 2 * np.log(((Y - Z @ B) ** 2).mean(0)), B
    def effets(s, r, b, t):
        """Effets moyens direct, indirect et total."""
        v = 1 / (1 - np.multiply.outer(r, s.om)); d = b * v.mean(-1) + t * (s.om * v).mean(-1); T = (b + t) / (1 - r); return d, T - d, T
A = Carte(W); WX = np.column_stack([X, W @ X[:, 1:]])
def covariance(r, b, s2, Z):
    """Inverse de l'information de Fisher, ordre : coefficients, rho."""
    G = W @ np.linalg.inv(I - r * W); m = G @ Z @ b; q = Z.shape[1]; J = np.zeros((q + 2, q + 2)); J[:q, :q] = Z.T @ Z / s2; J[:q, q] = J[q, :q] = Z.T @ m / s2; J[q, q] = np.trace(G @ G + G.T @ G) + m @ m / s2; J[q, q + 1] = J[q + 1, q] = np.trace(G) / s2; J[q + 1, q + 1] = N / 2 / s2 ** 2; return np.linalg.inv(J)[:q + 1, :q + 1]
c2 = lambda x, k: math.erfc(math.sqrt(x / 2)) if k == 1 else math.exp(-x / 2)
aic = lambda L, k: 2 * k - 2 * (float(L) - N / 2 * (math.log(2 * math.pi) + 1)); h = np.random.default_rng(66); ETUDE = {}
Q95 = lambda z: tuple(np.quantile(z, [.025, .975]))
for t, y, n in (("densité de PME, 2022", pme, "pme"), ("emploi industriel, 2014", ind, "ind")):
    L, r, B, s2 = A.sar(y, WX); r, b, s2 = float(r[0]), B[:, 0], float(s2[0]); K = covariance(r, b, s2, WX); S = np.sqrt(np.diag(K)); Ls, bs = A.mco(y, WX); La = A.sar(y, X); Le = A.sem(y, X); LR = [2 * float(L[0] - q[0]) for q in (Ls, La[0], Le)]
    print(f"\n2. SDM, {t} : rho {r:.2f} ({S[5]:.2f})\n   urbanisation {b[1]:.2f} ({S[1]:.2f}), chez les voisines {b[3]:.2f} ({S[3]:.2f}) ; analphabétisme {b[2]:.2f} ({S[2]:.2f}), chez les voisines {b[4]:.2f} ({S[4]:.2f})"); E = ETUDE[n] = dict(r=r, b=b, s2=s2, S=S, LR=LR, aic=(aic(Ls[0], 6), aic(La[0][0], 5), aic(Le[0], 5), aic(L[0], 7)), slx=bs[:, 0])
    z = h.multivariate_normal(np.r_[b, r], K, 100000); z = z[abs(z[:, 5]) < 1]
    for v, i in (("urbanisation", 1), ("analphabétisme", 2)): e, q = A.effets(r, b[i], b[i + 2]), [Q95(w) for w in A.effets(z[:, 5], z[:, i], z[:, i + 2])]; E[v] = (e, q); print(f"   {v:<15}" + "   ".join(f"{m} {e[k]:.2f} [{q[k][0]:.2f} ; {q[k][1]:.2f}]" for k, m in enumerate(("direct", "indirect", "total"))) + f"   (SLX : total {bs[i, 0] + bs[i + 2, 0]:.2f})")
    p = []
    for q, (Z, k) in enumerate(((WX, 1), (X, 2), (X, 2))):                       # cartes simulées sous chaque modèle plus simple
        if q == 0: b0 = bs[:, 0]; Y = (WX @ b0)[:, None] + math.sqrt(((y - WX @ b0) ** 2).mean()) * h.normal(size=(N, 4000)); L0 = A.mco(Y, WX)[0]
        elif q == 1: b0 = La[2][:, 0]; Y = np.linalg.solve(I - La[1][0] * W, (X @ b0)[:, None] + math.sqrt(La[3][0]) * h.normal(size=(N, 4000))); L0 = A.sar(Y, X)[0]
        else:
            l = max(A.G, key=lambda l: A.L[np.argmin(abs(A.G - l))] - N / 2 * math.log(np.linalg.lstsq((I - l * W) @ X, (I - l * W) @ y, rcond=None)[1][0])); M = I - l * W; b0 = np.linalg.lstsq(M @ X, M @ y, rcond=None)[0]; Y = (X @ b0)[:, None] + np.linalg.solve(M, math.sqrt(((M @ (y - X @ b0)) ** 2).mean()) * h.normal(size=(N, 4000))); L0 = A.sem(Y, X)
        p.append((1 + (2 * (A.sar(Y, WX)[0] - L0) >= LR[q]).sum()) / 4001)
    E["p"] = p; print(f"   se simplifie en SLX ? LR {LR[0]:.2f}, p simulée {p[0]:.3f} ; en SAR ? {LR[1]:.2f}, {p[1]:.3f} ; en SEM ? {LR[2]:.2f}, {p[2]:.3f}\n   AIC : SLX {E['aic'][0]:.1f}, SAR {E['aic'][1]:.1f}, SEM {E['aic'][2]:.1f}, SDM {E['aic'][3]:.1f}")

print("\n3. Le total est stable, le partage ne l'est pas : on impose rho, on réestime le reste (analphabétisme)"); PROFIL = {}
for n, y in (("pme", pme), ("ind", ind)):
    o = []
    for r in np.linspace(-.8, .8, 33): B = np.linalg.lstsq(WX, y - r * W @ y, rcond=None)[0]; e = y - r * W @ y - WX @ B; o.append((r, np.log(1 - r * A.om).sum() - N / 2 * math.log(e @ e / N), B[4], *A.effets(r, B[2], B[4])))
    o = np.array(o); ok = o[:, 1] > A.sar(y, WX)[0][0] - 1.92; PROFIL[n] = (o, ok); q = o[ok]; print(f"   {n} : rho compatibles de {q[0, 0]:.2f} à {q[-1, 0]:.2f} ; theta de {q[0, 2]:.2f} à {q[-1, 2]:.2f} ; total de {q[:, 5].min():.2f} à {q[:, 5].max():.2f}")

print("\n4. Le modèle prudent est-il prudent ? Effet indirect de l'analphabétisme dans six mondes"); MONDES = {}
def mondes(A, X, S, sg=.45):
    """Pour chaque monde : vrai effet indirect, puis moyenne et erreur typique de cinq méthodes."""
    n, W = A.n, A.W; J = np.eye(n); V = np.linalg.inv(J - .5 * W); WX = np.column_stack([X, W @ X[:, 1:]]); o = {}; e = lambda b, t: float(A.effets(.5, b, t)[1])
    a = X @ [0, -.1, -.6]; m = {"rien ne déborde": (a, J, 0), "SLX": (a + W @ X @ [0, -.3, -.6], J, -.6), "SAR": (V @ a, V, e(-.6, 0)), "SEM": (a, V, 0), "SDM": (V @ (a + W @ X @ [0, -.2, -.3]), V, e(-.6, -.3)), "oubli": (X @ [0, -.1, -.3] + V @ (-.3 * (X[:, 2] - X[:, 2].mean())), V, 0)}
    for k, (mu, H, vrai) in m.items():
        Y = mu[:, None] + H @ (sg * h.normal(size=(n, S))); L1, B1 = A.mco(Y, X); L2, B2 = A.mco(Y, WX); L3, r3, B3, _ = A.sar(Y, X); L4 = A.sem(Y, X); L5, r5, B5, _ = A.sar(Y, WX); s3, s5 = A.effets(r3, B3[2], 0), A.effets(r5, B5[2], B5[4]); zero = 0 * L1; E = np.array([zero, B2[4], s3[1], zero, s5[1]]); j = np.array([8 - 2 * L1, 12 - 2 * L2, 10 - 2 * L3, 10 - 2 * L4, 14 - 2 * L5]).argmin(0)
        E = np.array([zero, B2[4], s3[1], s5[1], E[j, np.arange(S)]]); o[k] = (vrai, E.mean(1), np.sqrt(((E - vrai) ** 2).mean(1)), s5[0].mean()); print(f"   {k:<16} vrai {vrai:5.2f} ; moyennes : SLX {E[1].mean():5.2f}, SAR {E[2].mean():5.2f}, SDM {E[3].mean():5.2f} ; erreurs typiques : zéro {o[k][2][0]:.2f}, SLX {o[k][2][1]:.2f}, SAR {o[k][2][2]:.2f}, SDM {o[k][2][3]:.2f}, meilleur AIC {o[k][2][4]:.2f}")
    return o
print("  a) 48 wilayas, 5 000 cartes par monde"); MONDES[48] = mondes(A, X, 5000)
c = 25; k = np.arange(c * c).reshape(c, c); K = np.zeros((c * c, c * c))
for a, b in ((k[:, 1:], k[:, :-1]), (k[1:], k[:-1])): K[a.ravel(), b.ravel()] = K[b.ravel(), a.ravel()] = 1
K /= K.sum(1, keepdims=True); G = Carte(K, 98); x = np.linalg.solve(np.eye(c * c) - .6 * K, h.normal(size=(c * c, 2))); x = (x - x.mean(0)) / x.std(0) * X[:, 1:].std(0) + X[:, 1:].mean(0)
print("  b) damier de 625 cases, 1 000 cartes par monde"); MONDES[625] = mondes(G, np.column_stack([np.ones(c * c), x]), 1000)
print(f"   oubli : effet direct trouvé par le SDM {MONDES[48]['oubli'][3]:.2f} et {MONDES[625]['oubli'][3]:.2f}, au lieu de -0,30")

print("\n5. Les intervalles du SDM sont-ils justes ? 2 000 cartes, SDM des PME et de l'industrie"); COUV = {}
for n in ETUDE:
    E = ETUDE[n]; v = np.array(E["analphabétisme"][0]); Y = np.linalg.solve(I - E["r"] * W, (WX @ E["b"])[:, None] + math.sqrt(E["s2"]) * h.normal(size=(N, 2000))); _, r, B, s2 = A.sar(Y, WX); ok = np.zeros(3)
    for k in range(2000): z = h.multivariate_normal(np.r_[B[:, k], r[k]], covariance(r[k], B[:, k], s2[k], WX), 1000); z = z[abs(z[:, 5]) < 1]; q = np.quantile(np.array(A.effets(z[:, 5], z[:, 2], z[:, 4])), [.025, .975], axis=1); ok += (q[0] < v) & (v < q[1])
    COUV[n] = 100 * ok / 2000; print(f"   {n} : l'intervalle à 95 % contient la vérité : direct {COUV[n][0]:.0f} %, indirect {COUV[n][1]:.0f} %, total {COUV[n][2]:.0f} %")

E = ETUDE["pme"]; dix = np.argsort(-ana)[:10]; d = np.zeros(N); d[dix] = -.5; P = 100 * (np.exp(np.linalg.solve(I - E["r"] * W, E["b"][2] * d + E["b"][4] * W @ d)) - 1); P2 = 100 * (np.exp(E["slx"][2] * d + E["slx"][4] * W @ d) - 1); autres = np.setdiff1d(np.arange(N), dix)
print(f"\n6. Cinq points d'analphabétisme en moins dans les dix wilayas les plus touchées : {', '.join(nom[i] for i in dix)}\n   écart de densité de PME associé, SDM : {P[dix].mean():.0f} % en moyenne chez elles, {P[autres].mean():.1f} % ailleurs ; SLX : {P2[dix].mean():.0f} % et {P2[autres].mean():.1f} %\n   ailleurs, les plus concernées : {', '.join(f'{nom[i]} {P[i]:.0f} %' for i in autres[np.argsort(-P[autres])][:4])}")
