"""ECO3, chapitre 4 : le SEM, les voisins par les erreurs. NumPy seul.
   Depuis la racine du dépôt :  python volumes/ECO3/code/04.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=3, suppress=True)

print("1. Trois villages sur une route, lambda = 0,5 (exemple inventé)"); R3 = np.array([[0, 1, 0], [.5, 0, .5], [0, 1, 0]]); B3 = np.eye(3) - .5 * R3; V3 = np.linalg.inv(B3); S3 = V3 @ V3.T; c3 = S3 / np.sqrt(np.outer(np.diag(S3), np.diag(S3)))
print(f"un choc de 3 en A donne u = {V3 @ [3, 0, 0]} ; variances de u {np.diag(S3)} ; corrélations A-B {c3[0, 1]:.2f}, A-C {c3[0, 2]:.2f}"); Q3 = B3.T @ B3; POI = -Q3[1, [0, 2]] / Q3[1, 1]; print(f"prévoir B connaissant A et C : poids {POI}")

D, N = "donnees/", 48; lire = lambda f: list(csv.DictReader(open(D + f, encoding="utf8"))); T = lire("algerie/wilayas_2008.csv"); code, nom = [r["code"] for r in T], [r["wilaya"] for r in T]; pop, urb, ana = (np.array([float(r[k]) for r in T]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for r in lire("algerie/contiguite_48.csv"): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); I = np.eye(N); om = np.linalg.eigvals(W).real; un = np.ones(N); ind = np.log(1000 * np.array([float(r["emploi"]) for r in lire("pme/industrie_2014.csv")]) / pop); pme = np.log(1000 * np.array([float(r["pme"]) for r in lire("pme/pme_48.csv") if r["periode"] == "2022-12"]) / pop); XU, XA = np.column_stack([un, urb / 10]), np.column_stack([un, urb / 10, ana / 10])
GR = np.linspace(-.95, .98, 194); LD = np.log(1 - np.outer(GR, om)).sum(1)
def grille(X):
    """Prépare, pour chaque lambda, la projection qui élimine X."""
    o = []
    for l in GR: A = I - l * W; Q = np.linalg.qr(A @ X)[0]; o.append(A - Q @ (Q.T @ A))
    return np.array(o)
def sem(Y, X, P=None):
    """Maximum de vraisemblance, une colonne de Y par échantillon : log-vraisemblance et lambda."""
    Y = Y.reshape(N, -1); P = grille(X) if P is None else P; L = np.array([d - N / 2 * np.log(((M @ Y) ** 2).sum(0) / N) for M, d in zip(P, LD)]); k = np.clip(L.argmax(0), 1, len(GR) - 2); j = np.arange(Y.shape[1]); a, b, c = L[k - 1, j], L[k, j], L[k + 1, j]; return b, GR[k] + .5 * (GR[1] - GR[0]) * (a - c) / (a - 2 * b + c)
def mcg(y, X, l):
    """Moindres carrés après filtrage par I - lW : pentes, variance, covariance."""
    A = I - l * W; Z = A @ X; K = np.linalg.inv(Z.T @ Z); b = K @ Z.T @ A @ y; e = A @ y - Z @ b; s = e @ e / N; return b, s, s * K, e
def hausman(y, X, l):
    """Compare les pentes des moindres carrés et du SEM, constante exclue."""
    b, s, K, _ = mcg(y, X, l); H = np.linalg.pinv(X); V = np.linalg.inv(I - l * W); VO = s * H @ V @ V.T @ H.T; t = H @ y - b; d = t[1:]; return d @ np.linalg.solve((VO - K)[1:, 1:], d), H @ y, b, np.sqrt(np.diag(K)), np.sqrt(np.diag(VO)), t @ np.linalg.solve(VO - K, t)
c2 = lambda x, k: math.erfc(math.sqrt(x / 2)) if k == 1 else math.exp(-x / 2); aic = lambda L, k: 2 * k - 2 * (L - N / 2 * (math.log(2 * math.pi) + 1)); mco = lambda y, X: -N / 2 * math.log(((y - X @ np.linalg.lstsq(X, y, rcond=None)[0]) ** 2).mean())
def durbin(Y, X):
    Y = Y.reshape(N, -1); Z = np.column_stack([X, W @ X[:, 1:]]); P = np.linalg.pinv(Z); U, V = Y - Z @ (P @ Y), W @ Y; V = V - Z @ (P @ V); s = (U * U).sum(0) - 2 * np.outer(GR, (U * V).sum(0)) + np.outer(GR ** 2, (V * V).sum(0)); return (LD[:, None] - N / 2 * np.log(s / N)).max(0)
h = np.random.default_rng(34); CAS = {}
for t, y, X, n in (("industrie ~ urbanisation + analphabétisme", ind, XA, "ind"), ("PME ~ urbanisation", pme, XU, "pme"), ("PME ~ urbanisation + analphabétisme", pme, XA, "pme2")):
    L, l = (float(v[0]) for v in sem(y, X)); H, bo, b, sb, so, Hc = hausman(y, X, l); k = X.shape[1] - 1; Lo, Ld = mco(y, X), float(durbin(y, X)[0]); _, s, _, _ = mcg(y, X, l); V = np.linalg.inv(I - l * W)
    PG = grille(X); Y = X @ b[:, None] + V @ (math.sqrt(s) * h.normal(size=(N, 2000))); Ls, ls = sem(Y, X, PG); HS = np.array([hausman(Y[:, i], X, ls[i])[0] for i in range(2000)]); FC = 2 * (durbin(Y, X) - Ls); lr, fc = 2 * (L - Lo), 2 * (Ld - L); Y0 = X @ bo[:, None] + math.sqrt(((y - X @ bo) ** 2).mean()) * h.normal(size=(N, 2000)); L0 = -N / 2 * np.log(((Y0 - X @ (np.linalg.pinv(X) @ Y0)) ** 2).mean(0)); LR0 = 2 * (sem(Y0, X, PG)[0] - L0); e = y - X @ bo
    CAS[n] = dict(Hc=Hc, l=l, bo=bo, b=b, so=so, sb=sb, s=s, lr=lr, plr=(1 + (LR0 >= lr).sum()) / 2001, H=H, pH=c2(H, k), pHs=(1 + (HS >= H).sum()) / 2001, fc=fc, pfc=c2(fc, k), pfcs=(1 + (FC >= fc).sum()) / 2001, aic=(aic(Lo, k + 2), aic(L, k + 3), aic(Ld, 2 * k + 3)), taille=100 * (HS > (3.841 if k == 1 else 5.991)).mean(), mor=e @ W @ e / (e @ e), R2=1 - e @ e / ((y - y.mean()) ** 2).sum()); q = CAS[n]
    print(f"\n2. {t}\n   lambda {l:.2f} ; AIC : linéaire {q['aic'][0]:.1f}, SEM {q['aic'][1]:.1f}, SDM {q['aic'][2]:.1f} ; Moran des résidus ordinaires {q['mor']:.2f} ; R2 {q['R2']:.2f}\n   pentes ordinaires {bo[1:]} (écarts justes si le SEM est vrai {so[1:]}) ; SEM {b[1:]} ({sb[1:]})\n   lambda = 0 ? LR {lr:.2f}, p simulée {q['plr']:.3f} ; Hausman {H:.2f}, p {q['pH']:.3f}, p simulée {q['pHs']:.3f} (refus à tort {q['taille']:.0f} %) ; avec la constante {Hc:.2f} ; facteur commun {fc:.2f}, p {q['pfc']:.3f}, p simulée {q['pfcs']:.3f}")

print("\n3. Prévoir une wilaya manquante, les 47 autres étant connues"); GP = np.linspace(-.9, .95, 75); SIG = [np.linalg.inv(I - l * W) @ np.linalg.inv(I - l * W).T for l in GP]
def manquante(y, X, i):
    """Moindres carrés puis SEM, estimés sans i ; prévision de i, et son écart-type."""
    o = np.arange(N) != i; b = np.linalg.lstsq(X[o], y[o], rcond=None)[0]; m = None
    for l, S in zip(GP, SIG):
        K = np.linalg.inv(S[np.ix_(o, o)]); G = np.linalg.inv(X[o].T @ K @ X[o]) @ X[o].T @ K @ y[o]; e = y[o] - X[o] @ G; s = e @ K @ e / 47; v = np.linalg.slogdet(K)[1] / 2 - 47 / 2 * math.log(s)
        if m is None or v > m[0]: m = (v, X[i] @ G + S[i, o] @ K @ e, l)
    return X[i] @ b, m[1]
eqm = lambda e: math.sqrt((e ** 2).mean()); PREV = {}
for n, y, X in (("pme", pme, XU), ("pme2", pme, XA), ("ind", ind, XA)):
    q = np.array([manquante(y, X, i) for i in range(N)]); u = np.array([y[np.arange(N) != i].mean() for i in range(N)]); w = W @ y; PREV[n] = (eqm(y - u), eqm(y - w), eqm(y - q[:, 0]), eqm(y - q[:, 1]), q, (abs(y - q[:, 1]) < abs(y - q[:, 0])).sum()); print(f"{n:<5} erreur typique (logarithme) : moyenne du pays {PREV[n][0]:.3f}, moyenne des voisines {PREV[n][1]:.3f}, régression {PREV[n][2]:.3f}, SEM {PREV[n][3]:.3f} ; le SEM fait mieux dans {PREV[n][5]} wilayas sur 48")
for w_ in ("Bejaia", "Tipaza", "Mila"): i = nom.index(w_); q = PREV["pme"][4][i]; print(f"{w_} : vraie densité {math.exp(pme[i]):.1f} ; régression {math.exp(q[0]):.1f} ; SEM {math.exp(q[1]):.1f}")

print("\n4. Une variable oubliée fabrique un lambda : 5 000 cartes sans aucune dépendance des erreurs"); PU, PA, OUBLI = grille(XU), grille(XA), {}; ZX = np.column_stack([XA, W @ XA[:, 1:]])
for t, Z in (("l'analphabétisme agit chez soi", XA), ("et aussi chez les voisines", ZX)):
    a = np.linalg.lstsq(Z, pme, rcond=None)[0]; e = pme - Z @ a; Y = (Z @ a)[:, None] + math.sqrt(e @ e / (N - Z.shape[1])) * h.normal(size=(N, 5000))
    for v, X, P in (("oublié", XU, PU), ("inclus", XA, PA)): L, l = sem(Y, X, P); L0 = -N / 2 * np.log(((Y - X @ (np.linalg.pinv(X) @ Y)) ** 2).mean(0)); OUBLI[t, v] = (l.mean(), 100 * (2 * (L - L0) > 3.841).mean(), 100 * (l >= CAS["pme"]["l"]).mean()); print(f"{t}, {v} : lambda moyen {OUBLI[t, v][0]:.2f}, « net » dans {OUBLI[t, v][1]:.0f} % des cartes, aussi grand que le nôtre dans {OUBLI[t, v][2]:.0f} %")
