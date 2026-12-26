"""ECO3, chapitre 10 : choisir un modèle par la théorie. NumPy seul, une demi-minute environ.
   Depuis la racine du dépôt :  python volumes/ECO3/code/10.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=2, suppress=True)

print("1. Deux communes qui s'imitent : c = 1, préférences 10 et 20 (exemple inventé)"); W2 = np.array([[0., 1], [1, 0]]); c = 1; r = c / (1 + c); V2 = np.linalg.inv(np.eye(2) - r * W2) / (1 + c); JEU = (r, V2 @ [10, 20], V2 @ [6, 0])
print(f"rho = {r} ; équilibre {JEU[1]} ; si la première commune veut 6 de plus, les taux montent de {JEU[2]}")

D, N = "donnees/", 48
def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T = lire("algerie/wilayas_2008.csv"); code, nom = [r["code"] for r in T], [r["wilaya"] for r in T]
pop, urb, ana = (np.array([float(r[k]) for r in T]) for k in ("population", "urbanisation", "analphabetisme"))
C = np.zeros((N, N))
for r in lire("algerie/contiguite_48.csv"): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); XA = np.column_stack([un, urb / 10, ana / 10]); XP = np.column_stack([un, urb / 10, np.log(pop)])
def par_code(l, k): d = {r["code"]: float(r[k]) for r in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for r in lire("eau/credits_48.csv"): eau[code.index(r["code"])] += float(r["consommation_kda"])
Y = {"PME": 1000 * par_code([r for r in lire("pme/pme_48.csv") if r["periode"] == "2022-12"], "pme") / pop, "industrie": 1000 * par_code(lire("pme/industrie_2014.csv"), "emploi") / pop, "ANSEJ": 1000 * par_code([r for r in lire("pme/ansej_48.csv") if r["periode"] == "2015-12"], "projets") / pop, "eau": eau / pop}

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
G = np.round(np.arange(-1.4, .961, .02), 2); cst = N * (math.log(2 * math.pi) + 1); FA, FP = Famille(W, XA, G), Famille(W, XP, G)
def nbp(m): r, t, l = FAMILLE[m]; return 4 + r + 2 * t + l
def aicc(L, m): k = nbp(m); return 2 * k - 2 * L + cst + 2 * k * (k + 1) / (N - k - 1)
def plage(F, y, m, q):
    """Valeurs de rho (q = 0) ou de lambda (q = 1) compatibles à 95 %."""
    R, t, K = F.plages(m); y = y[:, None]; T = F.W @ y; L = np.array([F.tranche(t, k, y, T, R)[:, 0] for k in K]); ok = np.argwhere(L > L.max() - 1.92); z = G[R[ok[:, 1]]] if q == 0 else G[K[ok[:, 0]]]; return z.min(), z.max()
def sommet(F, y):
    """Le rho du SAR, affiné par une parabole entre trois points de la grille."""
    y = y[:, None]; L = F.tranche(0, F.z, y, F.W @ y, np.arange(len(G)))[:, 0]; k = L.argmax(); a, b, c = L[k - 1:k + 2]; return G[k] + .01 * (a - c) / (a - 2 * b + c)
print("\n2. Quatre théories face aux données"); RES = {}
for n, y, F in (("PME", Y["PME"], FA), ("industrie", Y["industrie"], FA), ("ANSEJ", Y["ANSEJ"], FA), ("eau", Y["eau"], FP), ("eau sans population", Y["eau"], FA)):
    y = np.log(y); R = {}
    for m in FAMILLE: L, r, l, B = F.ajuste(y, m); R[m] = dict(a=aicc(L[0], m), r=r[0], l=l[0], b=B[1:, 0], L=L[0])
    a = np.array([R[m]["a"] for m in FAMILLE]); w = np.exp(-(a - a.min()) / 2); w = 100 * w / w.sum(); X = F.Z[0]; e = y - X @ (np.linalg.pinv(X) @ y); RES[n] = dict(R=R, w=dict(zip(FAMILLE, w)), mor=e @ W @ e / (e @ e), R2=1 - e @ e / ((y - y.mean()) ** 2).sum(), rho=plage(F, y, "SAR", 0), sar=sommet(F, y)); q = RES[n]
    print(f"   {n:<20} poids : " + ", ".join(f"{m} {v:.0f} %" for m, v in q["w"].items()) + f"\n{'':24}Moran des résidus linéaires {q['mor']:.2f} ; R2 {q['R2']:.2f} ; SAR : rho {q['sar']:.2f} [{q['rho'][0]:.2f} ; {q['rho'][1]:.2f}] ; SDM : rho {R['SDM']['r']:.2f}, coefficients {R['SDM']['b']}")

print("\n3. ANSEJ : aurions-nous vu une imitation ? Test de rho = 0, 4 000 cartes"); h = np.random.default_rng(1010); PUISS = {}; y = np.log(Y["ANSEJ"]); L, r, l, B = FA.ajuste(y, "linéaire"); s = math.sqrt(((y - XA @ B[:, 0]) ** 2).mean()); J = np.eye(N)
def lr(Y): return 2 * (FA.ajuste(Y, "SAR")[0] - FA.ajuste(Y, "linéaire")[0])
seuil = np.quantile(lr((XA @ B)[:, :1] + s * h.normal(size=(N, 4000))), .95)
for r in (.2, .4, .6): PUISS[r] = 100 * (lr(np.linalg.solve(J - r * W, (XA @ B)[:, :1] + s * h.normal(size=(N, 4000)))) > seuil).mean(); print(f"   si rho = {r} : détecté dans {PUISS[r]:.0f} % des cartes")

print("\n4. Partir d'une théorie, ou des données ? Écart courant sur l'effet total et sur l'effet indirect"); S = 3000; M5 = ("linéaire", "SLX", "SAR", "SDM", "SDEM"); PAR = {"linéaire": (0, 0, 0), "SLX": (0, -.5, 0), "SAR": (.5, 0, 0), "SDM": (.5, -.3, 0), "SDEM": (0, -.5, .5)}; ERR = {k: [] for k in ("théorie juste", "théorie fausse", "AICc", "moyenne", "toujours GNS", "juste, avec garde-fou", "fausse, avec garde-fou")}; CHOIX = []
for v in M5:
    r, t, l = PAR[v]; b = np.array([0, -.05, -.6, t / 5, t]); vrai = FA.effets(np.array([r]), b[:, None])[1:, 0]; Z = np.linalg.solve(J - r * W, (FA.Z[1] @ b)[:, None] + np.linalg.solve(J - l * W, .4 * h.normal(size=(N, S)))); e, a = {}, {}
    for m in FAMILLE: L, rr, ll, B = FA.ajuste(Z, m); e[m] = np.abs(FA.effets(rr, B)[1:] - vrai[:, None]); a[m] = aicc(L, m); e[m, "s"] = FA.effets(rr, B)[1:]
    ta = np.array([a[m] for m in FAMILLE]); te = np.array([e[m] for m in FAMILLE]); ts = np.array([e[m, "s"] for m in FAMILLE]); j = ta.argmin(0); k = np.arange(S); best = te[j, :, k].T; w = np.exp(-(ta - ta.min(0)) / 2); w /= w.sum(0); med = lambda z: np.median(z, 1); garde = lambda m: np.where(a[m] > ta.min(0) + 4, best, e[m]); CHOIX.append(100 * (j == list(FAMILLE).index(v)).mean())
    ERR["théorie juste"].append(med(e[v])); ERR["théorie fausse"].append(np.mean([med(e[m]) for m in M5 if m != v], 0)); ERR["AICc"].append(med(best)); ERR["moyenne"].append(med(np.abs((w[:, None] * ts).sum(0) - vrai[:, None]))); ERR["toujours GNS"].append(med(e["GNS"])); ERR["juste, avec garde-fou"].append(med(garde(v))); ERR["fausse, avec garde-fou"].append(np.mean([med(garde(m)) for m in M5 if m != v], 0))
for k, v in ERR.items(): ERR[k] = np.mean(v, 0); print(f"   {k:<24} total {ERR[k][0]:.2f} ; indirect {ERR[k][1]:.2f}")
print(f"   l'AICc désigne le vrai modèle dans {np.mean(CHOIX):.0f} % des cartes")
