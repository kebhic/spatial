"""ECO3, chapitre 7 : le SDEM, Durbin et erreurs. NumPy seul, une demi-minute environ.
   Depuis la racine du dépôt :  python volumes/ECO3/code/07.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=2, suppress=True)

print("1. Quatre villages autour d'un lac, dépendance 0,5, beta = 6, theta = 2 (exemple inventé)")
R4 = np.array([[0, .5, 0, .5], [.5, 0, .5, 0], [0, .5, 0, .5], [.5, 0, .5, 0]]); I4 = np.eye(4); V4 = np.linalg.inv(I4 - .5 * R4); LOC = 6 * I4 + 2 * R4
LAC = dict(sdem=LOC[:, 0], sdm=(V4 @ LOC)[:, 0], choc=6 * V4[:, 0]); print(f"x augmente de 1 en A : SDEM {LAC['sdem']}, SDM {LAC['sdm']} ; un choc de 6 en A : {LAC['choc']} dans les deux modèles")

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
    """Une matrice W et tout ce qu'il faut pour estimer vite SLX, SDM et SDEM (une colonne de Y par carte)."""
    def __init__(s, W, pas=194):
        s.W, s.n = W, len(W); s.om = np.linalg.eigvals(W).real; s.G = np.linspace(-.95, .98, pas); s.L = np.log(1 - np.outer(s.G, s.om)).sum(1)
    def pic(s, L):
        k = np.clip(L.argmax(0), 1, len(s.G) - 2); j = np.arange(L.shape[1]); a, b, c = L[k - 1, j], L[k, j], L[k + 1, j]; t = np.clip(.5 * (a - c) / (a - 2 * b + c), -1, 1); return b - .25 * (a - c) * t, s.G[k] + t * (s.G[1] - s.G[0])
    def sdm(s, Y, Z):
        """Vraisemblance, rho, coefficients."""
        Y = Y.reshape(s.n, -1); P = np.linalg.pinv(Z); U, T = Y - Z @ (P @ Y), s.W @ Y; V = T - Z @ (P @ T); q = (U * U).sum(0) - 2 * np.outer(s.G, (U * V).sum(0)) + np.outer(s.G ** 2, (V * V).sum(0)); L, r = s.pic(s.L[:, None] - s.n / 2 * np.log(q / s.n)); return L, r, P @ (Y - r * T)
    def sdem(s, Y, Z, garde=None):
        """Vraisemblance, lambda, coefficients, écarts-types des sommes de coefficients demandées par garde."""
        Y = Y.reshape(s.n, -1); L = []; F = getattr(s, "F", {}); cle = Z.shape[1]
        if cle not in F:
            F[cle] = []
            for l in s.G: A = np.eye(s.n) - l * s.W; q, r = np.linalg.qr(A @ Z); F[cle].append((A, q, np.linalg.inv(r)))
            s.F = F
        for (A, q, _), d in zip(F[cle], s.L): M = A @ Y; L.append(d - s.n / 2 * np.log(((M * M).sum(0) - ((q.T @ M) ** 2).sum(0)) / s.n))
        L, l = s.pic(np.array(L)); g = np.abs(s.G[:, None] - l).argmin(0); B, S = np.zeros((cle, Y.shape[1])), np.zeros((0 if garde is None else len(garde), Y.shape[1]))
        for k in np.unique(g):
            j = g == k; A, q, ri = F[cle][k]; M = A @ Y[:, j]; B[:, j] = ri @ (q.T @ M)
            if garde is not None: v = (((M - q @ (q.T @ M)) ** 2).sum(0)) / (s.n - cle); S[:, j] = np.sqrt(((garde @ ri) ** 2).sum(1)[:, None] * v)
        return L, l, B, S
    def slx(s, Y, Z, garde=None):
        Y = Y.reshape(s.n, -1); P = np.linalg.pinv(Z); B = P @ Y; q = ((Y - Z @ B) ** 2).sum(0); S = None if garde is None else np.sqrt(((garde @ P) ** 2).sum(1)[:, None] * q / (s.n - Z.shape[1])); return -s.n / 2 * np.log(q / s.n), B, S
    def effets(s, r, b, t): v = 1 / (1 - np.multiply.outer(r, s.om)); d = b * v.mean(-1) + t * (s.om * v).mean(-1); T = (b + t) / (1 - r); return d, T - d, T
A = Carte(W); WX = np.column_stack([X, W @ X[:, 1:]]); W2X = np.column_stack([WX, W @ W @ X[:, 1:]])
c2 = lambda x, k: math.erfc(math.sqrt(x / 2)) if k == 1 else math.exp(-x / 2); aic = lambda L, k: 2 * k - 2 * (float(L) - N / 2 * (math.log(2 * math.pi) + 1)); h = np.random.default_rng(77); ETUDE = {}
GARDE = np.array([[0, 1, 0, 0, 0], [0, 0, 0, 1, 0], [0, 1, 0, 1, 0], [0, 0, 1, 0, 0], [0, 0, 0, 0, 1], [0, 0, 1, 0, 1.]])       # direct, indirect, total : urbanisation puis analphabétisme
for t, y, n in (("densité de PME, 2022", pme, "pme"), ("emploi industriel, 2014", ind, "ind")):
    Le, l, B, S = A.sdem(y, WX, GARDE); Lx, Bx, Sx = A.slx(y, WX, GARDE); Lm, r, Bm = A.sdm(y, WX); Lg, rg, Bg = A.sdm(y, W2X); l, b, bm, r = float(l[0]), B[:, 0], Bm[:, 0], float(r[0]); E = ETUDE[n] = dict(l=l, b=b, e=GARDE @ b, s=S[:, 0], ex=GARDE @ Bx[:, 0], sx=Sx[:, 0], r=r, bm=bm, m=[float(q) for i in (1, 2) for q in A.effets(r, bm[i], bm[i + 2])], aic=(aic(Lx[0], 6), aic(Lm[0], 7), aic(Le[0], 7)), LR=2 * float(Le[0] - Lm[0]), LRx=2 * float(Le[0] - Lx[0]), G=(2 * float(Lg[0] - Lm[0]), 2 * float(Lg[0] - Le[0])), Lg=float(Lg[0]))
    print(f"\n2. {t} : SDEM lambda {l:.2f} ; AIC SLX {E['aic'][0]:.1f}, SDM {E['aic'][1]:.1f}, SDEM {E['aic'][2]:.1f} ; lambda = 0 ? LR {E['LRx']:.2f}")
    for k, v in enumerate(("urbanisation", "analphabétisme")): print(f"   {v:<15}" + " ; ".join(f"{m} SDEM {E['e'][3 * k + q]:.2f} ({E['s'][3 * k + q]:.2f}), SLX {E['ex'][3 * k + q]:.2f} ({E['sx'][3 * k + q]:.2f}), SDM {E['m'][3 * k + q]:.2f}" for q, m in enumerate(("direct", "indirect", "total"))))
    M = I - l * W; e = M @ (y - WX @ b); se = math.sqrt(e @ e / N); em = y - r * W @ y - WX @ bm; sm = math.sqrt(em @ em / N); q = {}
    for v, Y in (("SDEM", (WX @ b)[:, None] + np.linalg.solve(M, se * h.normal(size=(N, 5000)))), ("SDM", np.linalg.solve(I - r * W, (WX @ bm)[:, None] + sm * h.normal(size=(N, 5000))))): a, z, g = A.sdem(Y, WX)[0], A.sdm(Y, WX)[0], A.sdm(Y, W2X)[0]; d = 2 * (a - z); q[v] = (100 * ((d > 0) == (v == "SDEM")).mean(), (1 + (abs(d) >= abs(E["LR"])).sum()) / 5001, np.quantile(d, [.025, .975]), (1 + (2 * (g - (a if v == "SDEM" else z)) >= E["G"][v == "SDEM"]).sum()) / 5001)
    E["q"] = q; print(f"   SDEM ou SDM ? écart 2(SDEM - SDM) = {E['LR']:.2f} ; écarts courants : SDEM vrai {q['SDEM'][2]}, SDM vrai {q['SDM'][2]} ; bon choix : {q['SDEM'][0]:.0f} % si le SDEM est vrai, {q['SDM'][0]:.0f} % si le SDM est vrai\n   le grand modèle, avec le second cercle : coefficients de W2X {Bg[5:, 0]} ; se réduit en SDM ? LR {E['G'][0]:.2f}, p simulée {q['SDM'][3]:.2f} ; en SDEM ? LR {E['G'][1]:.2f}, p simulée {q['SDEM'][3]:.2f}")

print("\n3. Combien de territoires pour les distinguer ? Dépendance 0,5"); CHOIX = {}
def damier(c):
    k = np.arange(c * c).reshape(c, c); K = np.zeros((c * c, c * c))
    for a, b in ((k[:, 1:], k[:, :-1]), (k[1:], k[:-1])): K[a.ravel(), b.ravel()] = K[b.ravel(), a.ravel()] = 1
    K /= K.sum(1, keepdims=True); x = np.linalg.solve(np.eye(c * c) - .6 * K, h.normal(size=(c * c, 2))); x = (x - x.mean(0)) / x.std(0) * X[:, 1:].std(0) + X[:, 1:].mean(0); return Carte(K, 98), np.column_stack([np.ones(c * c), x])
MONDE = {}; bl, bg = np.array([0, -.1, -.6, -.3, -.6]), np.array([0, -.1, -.6, -.2, -.3])
for n, (G, Z), S in ((48, (A, X), 5000), (225, damier(15), 2000), (625, damier(25), 1000)):
    ZZ = np.column_stack([Z, G.W @ Z[:, 1:]]); J = np.eye(G.n); H = np.linalg.inv(J - .5 * G.W); VRAI = {"SDEM": (-.6, -.6, -1.2), "SDM": tuple(float(q) for q in G.effets(.5, -.6, -.3))}
    for v in VRAI:
        Y = H @ (.45 * h.normal(size=(G.n, S)) + (ZZ @ bg)[:, None]) if v == "SDM" else (ZZ @ bl)[:, None] + H @ (.45 * h.normal(size=(G.n, S)))
        Lx, Bx, Sx = G.slx(Y, ZZ, GARDE); Lm, r, Bm = G.sdm(Y, ZZ); Le, l, Be, Se = G.sdem(Y, ZZ, GARDE); CHOIX[n, v] = 100 * ((Le > Lm) == (v == "SDEM")).mean(); q = np.array([(GARDE @ Bx)[3:], np.array(G.effets(r, Bm[2], Bm[4])), (GARDE @ Be)[3:]]); w = np.array(VRAI[v])[None, :, None]; tq = 2.017 if n == 48 else 1.97
        MONDE[n, v] = dict(vrai=VRAI[v], moy=np.median(q, 2), err=np.sqrt(((q - w) ** 2).mean(2)), couv=[100 * (abs(q[k] - w[0]) < tq * s[3:]).mean(1) for k, s in ((0, Sx), (2, Se))])
        m = MONDE[n, v]; print(f"   {n:>3} territoires, vrai {v:<4} : bon choix {CHOIX[n, v]:.0f} % ; analphabétisme, vrai total {VRAI[v][2]:.2f} ; trouvé (médiane) SLX {m['moy'][0, 2]:.2f}, SDM {m['moy'][1, 2]:.2f}, SDEM {m['moy'][2, 2]:.2f} ; erreur typique SLX {m['err'][0, 2]:.2f}, SDM {m['err'][1, 2]:.2f}, SDEM {m['err'][2, 2]:.2f} ; intervalles justes du total : SLX {m['couv'][0][2]:.0f} %, SDEM {m['couv'][1][2]:.0f} %")

print("\n4. Pourquoi tant, ou si peu, de PME ? Décomposition du SDEM, écarts à la moyenne simple des wilayas, en logarithme"); E = ETUDE["pme"]; b, l = E["b"], E["l"]; u = pme - WX @ b; ce = lambda z: z - z.mean()
DEC = {"elle-même": ce(X[:, 1:] @ b[1:3]), "ses voisines": ce(WX[:, 3:] @ b[3:]), "erreurs voisines": ce(l * W @ u), "elle seule": ce(u - l * W @ u)}; TOT = ce(pme); assert np.allclose(sum(DEC.values()), TOT)
print(f"   part de la variance : " + ", ".join(f"{k} {100 * (v @ TOT) / (TOT @ TOT):.0f} %" for k, v in DEC.items()))
for w in ("Bejaia", "Tipaza", "Djelfa", "Tiaret"): i = nom.index(w); print(f"   {w:<7} {TOT[i]:+.2f} = " + " ".join(f"{k} {v[i]:+.2f}" for k, v in DEC.items()))
