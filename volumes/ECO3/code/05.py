"""ECO3, chapitre 5 : le SMA, la moyenne mobile spatiale. NumPy seul, une minute environ.
   Depuis la racine du dépôt :  python volumes/ECO3/code/05.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=2, suppress=True)

print("1. Quatre villages sur une route, lambda = 0,5 (exemple inventé)")
W4 = np.array([[0, 1, 0, 0], [.5, 0, .5, 0], [0, .5, 0, .5], [0, 0, 1, 0]]); I4 = np.eye(4)
MA4, AR4 = I4 + .5 * W4, np.linalg.inv(I4 - .5 * W4); S4, T4 = MA4 @ MA4.T, AR4 @ AR4.T
print(f"choc de 4 en A : SMA {MA4 @ [4, 0, 0, 0]} ; SEM {AR4 @ [4, 0, 0, 0]}\ncovariances de A avec A, B, C, D : SMA {np.round(S4[0], 3)} ; SEM {np.round(T4[0], 3)}\ninverse de la variance, ligne de A : SMA {np.linalg.inv(S4)[0]} ; SEM {np.linalg.inv(T4)[0]}")

D, N = "donnees/", 48
def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T = lire("algerie/wilayas_2008.csv"); code, nom = [r["code"] for r in T], [r["wilaya"] for r in T]
pop, urb, ana = (np.array([float(r[k]) for r in T]) for k in ("population", "urbanisation", "analphabetisme"))
C = np.zeros((N, N))
for r in lire("algerie/contiguite_48.csv"): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); I = np.eye(N); un = np.ones(N)
ind = np.log(1000 * np.array([float(r["emploi"]) for r in lire("pme/industrie_2014.csv")]) / pop)
pme = np.log(1000 * np.array([float(r["pme"]) for r in lire("pme/pme_48.csv") if r["periode"] == "2022-12"]) / pop)
XU, XA = np.column_stack([un, urb / 10]), np.column_stack([un, urb / 10, ana / 10])
PAS = np.where(C > 0, 1., 99.); np.fill_diagonal(PAS, 0)          # nombre de frontières à franchir
for k in range(N): PAS = np.minimum(PAS, PAS[:, [k]] + PAS[[k]])

GR = np.linspace(-.98, .98, 99)
def filtre(W, l, m):
    """Matrice qui transforme les erreurs en chocs indépendants."""
    return np.linalg.inv(np.eye(len(W)) + l * W) if m == "SMA" else np.eye(len(W)) - l * W
def prepare(W, X, m, G=GR):
    """Pour chaque lambda : projection, terme de la vraisemblance, terme de la vraisemblance restreinte."""
    om = np.linalg.eigvals(W).real; P, d = [], []
    for l in G:
        A = filtre(W, l, m); Z = A @ X; Q = np.linalg.qr(Z)[0]; P.append(A - Q @ (Q.T @ A))
        s = -np.log(1 + l * om).sum() if m == "SMA" else np.log(1 - l * om).sum(); d.append((s, s - .5 * np.linalg.slogdet(Z.T @ Z)[1]))
    return P, d, G, X.shape
def ajuste(Y, pr, restreinte=True):
    """Maximum (interpolé) et lambda, une colonne de Y par échantillon."""
    P, d, G, (n, k) = pr; Y = Y.reshape(n, -1); nu = n - k if restreinte else n; j = np.arange(Y.shape[1])
    L = np.array([c[restreinte] - nu / 2 * np.log(((M @ Y) ** 2).sum(0) / nu) for M, c in zip(P, d)]); q = np.clip(L.argmax(0), 1, len(G) - 2)
    a, b, c = L[q - 1, j], L[q, j], L[q + 1, j]; t = np.clip(.5 * (a - c) / (a - 2 * b + c), -1, 1)
    return b - .25 * (a - c) * t, G[q] + t * (G[1] - G[0])
def pentes(Y, X, l, m):
    """Moindres carrés après filtrage : coefficients, écarts-types, écart-type des chocs."""
    A = filtre(W, l, m); Z = A @ X; K = np.linalg.inv(Z.T @ Z); B = K @ Z.T @ A @ Y; s = ((A @ Y - Z @ B) ** 2).sum(0) / (N - X.shape[1]); return B, np.sqrt(np.multiply.outer(np.diag(K), s)), np.sqrt(s)

print("\n2. La vraisemblance du SMA près de -1 (densité de PME, urbanisation)"); BORD = []
for q in (1, 2, 3, 4, 6):
    P, d, _, _ = prepare(W, XU, "SMA", [-1 + 10. ** -q]); r = ((P[0] @ pme) ** 2).sum(); BORD.append((d[0][0] - 24 * math.log(r / 48), d[0][1] - 23 * math.log(r / 46))); print(f"   1 + lambda = 1e-{q} : ordinaire {BORD[-1][0]:7.2f} ; restreinte {BORD[-1][1]:7.2f}")

print("\n3. Trois études, SMA et SEM"); h = np.random.default_rng(55); ETUDE = {}; T2 = np.trace(W @ W + W.T @ W)
for t, y, X, n in (("industrie ~ urbanisation + analphabétisme", ind, XA, "ind"), ("PME ~ urbanisation", pme, XU, "pme"), ("PME ~ urbanisation + analphabétisme", pme, XA, "pme2")):
    PR = {m: prepare(W, X, m) for m in ("SMA", "SEM")}; e = y - X @ (np.linalg.pinv(X) @ y); s2 = e @ e / N; E = ETUDE[n] = dict(LM=(e @ W @ e / s2) ** 2 / T2)
    print(f"\n   {t} : test de départ, commun aux deux modèles, LM = {E['LM']:.2f}, p = {math.erfc(math.sqrt(E['LM'] / 2)):.3f}")
    for m in PR:
        F, L = ajuste(y, PR[m]); F0, L0 = ajuste(y, PR[m], False); b, sb, s = pentes(y, X, L[0], m); E[m] = dict(l=L[0], L=F[0], l0=L0[0], L0=F0[0], b=b, sb=sb, s=s); print(f"   {m} : lambda {L[0]:.2f} (vraisemblance ordinaire {L0[0]:.2f}) ; pentes {np.round(b[1:], 3)} ({np.round(sb[1:], 3)})")
    E["LR"], E["LR0"] = 2 * (E["SEM"]["L"] - E["SMA"]["L"]), 2 * (E["SEM"]["L0"] - E["SMA"]["L0"]); H = I - X @ np.linalg.pinv(X); ano = lambda U: np.array([((PAS == k) @ U * U).sum(0) / (PAS == k).sum() / (U ** 2).mean(0) for k in range(1, 6)]); E["cor"] = ano(e[:, None])[:, 0]
    for m in PR:
        Y = (X @ E[m]["b"])[:, None] + np.linalg.solve(filtre(W, E[m]["l"], m), E[m]["s"] * h.normal(size=(N, 5000))); z, z0 = (2 * (ajuste(Y, PR["SEM"], r)[0] - ajuste(Y, PR["SMA"], r)[0]) for r in (True, False)); k = ano(H @ Y)
        E[m] |= dict(bon=100 * ((z > 0) == (m == "SEM")).mean(), bon0=100 * ((z0 > 0) == (m == "SEM")).mean(), p=(1 + (z >= E["LR"]).sum()) / 5001, q=np.quantile(z, [.05, .95]), cor=k.mean(1), bande=np.quantile(k, [.05, .95], axis=1))
    print(f"   écart 2(SEM - SMA) = {E['LR']:.2f} ; aussi grand dans {100 * E['SMA']['p']:.1f} % des cartes SMA et {100 * E['SEM']['p']:.1f} % des cartes SEM\n   bon choix, vrai SMA {E['SMA']['bon']:.0f} %, vrai SEM {E['SEM']['bon']:.0f} % (vraisemblance ordinaire : {E['SMA']['bon0']:.0f} %, {E['SEM']['bon0']:.0f} %)\n   ressemblance des résidus à 1, 2, 3, 4, 5 frontières : {E['cor']} ; attendue SMA {E['SMA']['cor']} ; SEM {E['SEM']['cor']}")

print("\n4. Se tromper de modèle : la pente (vraie valeur 0,08)"); PR = {m: prepare(W, XU, m) for m in ("SMA", "SEM")}; FAUTE = {}
for v in PR:
    E = ETUDE["pme"][v]; Y = (XU @ [2.53, .08])[:, None] + np.linalg.solve(filtre(W, E["l"], v), E["s"] * h.normal(size=(N, 10000)))
    for m in PR:
        l = np.round(ajuste(Y, PR[m])[1], 2); b, s = np.zeros(10000), np.zeros(10000)
        for x in np.unique(l): j = l == x; B, S, _ = pentes(Y[:, j], XU, x, m); b[j], s[j] = B[1], S[1]
        FAUTE[v, m] = (b.mean(), b.std(), 100 * (abs(b - .08) < 2.013 * s).mean()); print(f"   vrai {v}, estimé {m} : moyenne {FAUTE[v, m][0]:.3f}, dispersion {FAUTE[v, m][1]:.3f}, intervalles justes {FAUTE[v, m][2]:.0f} %")

print("\n5. Se tromper de modèle : la portée d'un choc de 100 (études des PME)"); CHOC = {}
for w in ("Bejaia", "Djelfa", "Tindouf"):
    i = nom.index(w)
    for m in ("SMA", "SEM"): c = 100 * np.linalg.inv(filtre(W, ETUDE["pme"][m]["l"], m))[:, i]; o = np.delete(c, i); CHOC[w, m] = (c[i], o.sum(), (o > 1e-9).sum(), (o >= 1).sum()); print(f"   {w}, {m} : chez soi {c[i]:.0f}, ailleurs {o.sum():.0f} en tout, dans {(o > 1e-9).sum()} wilayas dont {(o >= 1).sum()} reçoivent au moins 1")

print("\n6. Combien de territoires pour distinguer ? Damiers simulés, lambda = 0,55"); PUISS = {}
for c in (7, 15, 25, 39):
    n = c * c; K = np.zeros((n, n)); k = np.arange(n).reshape(c, c)
    for a, b in ((k[:, 1:], k[:, :-1]), (k[1:], k[:-1])): K[a.ravel(), b.ravel()] = K[b.ravel(), a.ravel()] = 1
    K /= K.sum(1, keepdims=True); G = np.linspace(-.6, .96, 40) if c < 20 else np.linspace(.08, .92, 22); PR = {m: prepare(K, np.ones((n, 1)), m, G) for m in ("SMA", "SEM")}; o = []
    for v in PR: Y = np.linalg.solve(filtre(K, .55, v), h.normal(size=(n, 2000))); o.append(100 * ((ajuste(Y, PR["SEM"])[0] > ajuste(Y, PR["SMA"])[0]) == (v == "SEM")).mean())
    PUISS[n] = o; print(f"   {n:>4} cases : bon choix {o[0]:.1f} % si le SMA est vrai, {o[1]:.1f} % si le SEM est vrai")
