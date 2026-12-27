"""ECO5, chapitre 5 : la valise. Monter du petit modèle au grand, ou descendre du grand au petit ? NumPy, environ une minute.
   Depuis la racine du dépôt :  python volumes/ECO5/code/05.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(505); K1, K2, K3 = 3.841459, 5.991465, 7.814728; P1 = lambda v: math.erfc(math.sqrt(max(v, 0) / 2)); P2 = lambda v: math.exp(-max(v, 0) / 2); PHI = lambda x: .5 * math.erfc(-x / math.sqrt(2))
NOM = ("régression", "SLX", "SAR", "SEM", "SDM")

print("1. Deux chemins sur le même tableau (exemple inventé, 100 régions, deux variables)"); LV = dict(zip(NOM, (-140., -133., -138.6, -139.2, -132.4))); print("   " + " ; ".join(f"{k} {v}" for k, v in LV.items())); MAIN = {(a, b): 2 * (LV[b] - LV[a]) for a, b in (("régression", "SAR"), ("régression", "SEM"), ("SAR", "SDM"), ("SEM", "SDM"), ("SLX", "SDM"), ("régression", "SLX"))}; print("   " + " ; ".join(f"{b} contre {a} : {v:.1f}" for (a, b), v in MAIN.items()))

print("\n2. Choisir, puis faire comme si l'on n'avait pas choisi : intervalle à 95 % après un test sur l'autre variable (corrélation r)")
def couverture(r, g):                                                                                        # x et z de longueur 1, sigma = 1, gamma = g ; petit modèle et gamma estimé sont indépendants
    s = 1 / math.sqrt(1 - r * r); c = 1.959964; t = np.linspace(-8, 8, 4001); w = np.exp(-t * t / 2); w /= w.sum(); gh = g + s * t; garde = np.abs(gh) > c * s; F = np.vectorize(PHI); petit = PHI(c - r * g) - PHI(-c - r * g); grand = F(c * s + r * gh - r * g) - F(-c * s + r * gh - r * g); return float((w * np.where(garde, grand, petit)).sum())
GAM = np.linspace(0, 8, 81); COU = {r: np.array([couverture(r, g) for g in GAM]) for r in (0, .5, .7, .9)}
for r, v in COU.items(): print(f"   r = {r:<3} : au pire {100*v.min():.0f} % (gamma = {GAM[v.argmin()]:.1f}) ; gamma = 0 : {100*v[0]:.0f} %")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10]); XL = np.column_stack([X, W @ X[:, 1:]])
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}

class ATELIER:
    """Estime les cinq modèles sur plusieurs cartes, garde vraisemblance, effet total de la dernière variable et son écart-type, puis suit chaque stratégie."""
    G = np.linspace(-.95, .95, 191)
    def __init__(s, W, X):
        s.W, s.X, s.XL = W, X, np.column_stack([X, W @ X[:, 1:]]); s.n = len(W); I = np.eye(s.n); om = np.linalg.eigvals(W); s.ld = np.log(np.abs(1 - s.G[:, None] * om)).sum(1); s.A = [W @ np.linalg.inv(I - r * W) for r in s.G]; s.tr = np.array([np.sum(a * a) + np.sum(a * a.T) - 2 * np.trace(a) ** 2 / s.n for a in s.A]); s.BX = [X - r * (W @ X) for r in s.G]; s.PE = [np.linalg.pinv(b) for b in s.BX]; s.T = np.sum(W * W) + np.sum(W * W.T)
    def som(s, L): i = np.clip(L.argmax(0), 1, len(s.G) - 2); j = np.arange(L.shape[1]); a, b, c = L[i - 1, j], L[i, j], L[i + 1, j]; d = np.clip(.5 * (a - c) / np.minimum(a - 2 * b + c, -1e-12), -1, 1); return i, s.G[i] + d * (s.G[1] - s.G[0]), b - .25 * (a - c) * d
    def mco(s, Y, X, a): B = np.linalg.lstsq(X, Y, rcond=None)[0]; S = ((Y - X @ B) ** 2).sum(0); k = X.shape[1]; return dict(L=-s.n / 2 * np.log(S / s.n), t=a @ B, se=np.sqrt(S / (s.n - k) * (a @ np.linalg.inv(X.T @ X) @ a)), c=2.0 if s.n > 100 else 2.017, B=B, r=np.zeros(Y.shape[1]))
    def lag(s, Y, X, a):
        P = np.linalg.pinv(X); M = lambda U: U - X @ (P @ U); e, c = M(Y), M(s.W @ Y); r = s.G[:, None]; i, r, L = s.som(s.ld[:, None] - s.n / 2 * np.log(((e * e).sum(0) - 2 * r * (e * c).sum(0) + r * r * (c * c).sum(0)) / s.n)); B = P @ (Y - r * (s.W @ Y)); F = X @ B; s2 = ((Y - r * (s.W @ Y) - F) ** 2).mean(0); k, K = X.shape[1], Y.shape[1]; H = np.empty_like(F)
        for j in np.unique(i): m = i == j; H[:, m] = s.A[j] @ F[:, m]
        J = np.zeros((K, k + 1, k + 1)); J[:, :k, :k] = (X.T @ X)[None] / s2[:, None, None]; J[:, :k, k] = J[:, k, :k] = (X.T @ H / s2).T; J[:, k, k] = s.tr[i] + (H * H).sum(0) / s2; V = np.linalg.inv(J); t = (a @ B) / (1 - r); g = np.column_stack([a[None] / (1 - r)[:, None], t / (1 - r)]); return dict(L=L, t=t, se=np.sqrt(np.einsum("ki,kij,kj->k", g, V, g)), c=1.96, B=B, r=r)
    def sem(s, Y, a):
        WY = s.W @ Y; S = np.array([((U := Y - r * WY) - b @ (p @ U)).__pow__(2).sum(0) for r, b, p in zip(s.G, s.BX, s.PE)]); i, l, L = s.som(s.ld[:, None] - s.n / 2 * np.log(S / s.n)); B = np.empty((len(a), Y.shape[1])); se = np.empty(Y.shape[1])
        for j in np.unique(i): m = i == j; B[:, m] = s.PE[j] @ (Y[:, m] - s.G[j] * WY[:, m]); se[m] = np.sqrt(S[j, m] / s.n * (a @ np.linalg.inv(s.BX[j].T @ s.BX[j]) @ a))
        if len(l) == 1: b = s.X - l[0] * (s.W @ s.X); B = np.linalg.lstsq(b, Y - l[0] * WY, rcond=None)[0]                  # une seule carte : au sommet exact
        return dict(L=L, t=a @ B, se=se, c=1.96, B=B, r=l)
    def lm(s, Y, X):                                                                                         # erreurs, influence, et leurs versions robustes
        P = np.linalg.pinv(X); M = lambda U: U - X @ (P @ U); E = M(Y); s2 = (E * E).mean(0); G = M(s.W @ (Y - E)); D = np.maximum((G * G).sum(0) / s2, 1e-12); T = s.T; l = (E * (s.W @ E)).sum(0) / s2; r = (E * (s.W @ Y)).sum(0) / s2; return l * l / T, r * r / (T + D), (l - T / (T + D) * r) ** 2 * (T + D) / (T * D), (r - l) ** 2 / D
    def tout(s, Y): a = np.array([0, 0, 1.]); b = np.array([0, 0, 1., 0, 1]); return [s.mco(Y, s.X, a), s.mco(Y, s.XL, b), s.lag(Y, s.X, a), s.sem(Y, a), s.lag(Y, s.XL, b)]
    def classique(s, q): e, l, re, rl = q; x, y = e > K1, l > K1; return np.where(x & y, np.where(re > rl, 3, 2), np.where(x, 3, np.where(y, 2, 0)))      # si les deux sonnent, le plus grand robuste tranche
    def montee(s, Y, m): return s.classique(s.lm(Y, s.X))
    def descente(s, Y, m):
        L = [q["L"] for q in m]; lr = [2 * (L[4] - L[j]) for j in (1, 2, 3)]; p1, p2, p3 = np.vectorize(P1)(lr[0]), np.vectorize(P2)(lr[1]), np.vectorize(P2)(lr[2]); p = np.array([p1, p2, p3]); j = p.argmax(0) + 1; v = np.where(p.max(0) < .05, 4, j); bas = np.array([2 * (L[1] - L[0]) < K2, 2 * (L[2] - L[0]) < K1, 2 * (L[3] - L[0]) < K1]); k = np.arange(len(v)); return np.where((v < 4) & bas[np.minimum(v, 3) - 1, k], 0, v)
    def milieu(s, Y, m): L = [q["L"] for q in m]; n, k = s.n, 5; F = (np.exp(2 * (L[1] - L[0]) / n) - 1) * (n - k) / 2; ok = F > (3.214 if n < 100 else 3.034); e, l, _, _ = s.lm(Y, s.XL); return np.where(ok, np.where((e > K1) | (l > K1), 4, 1), s.classique(s.lm(Y, s.X)))      # d'abord les voisines (test F), puis les tests de Lagrange
STR = {"montée": "montee", "descente": "descente", "voisines d'abord": "milieu"}
w = ATELIER(W, X)

print("\n3. Trois études, trois chemins"); ETU = {}
for q, y in Y.items():
    y = y[:, None]; m = w.tout(y); ETU[q] = m; L = [float(v["L"][0]) for v in m]; v = {k: NOM[int(getattr(w, f)(y, m)[0])] for k, f in STR.items()}; ETU[q, "v"] = v; ETU[q, "lr"] = lr = [2 * (L[4] - L[1]), 2 * (L[4] - L[2]), 2 * (L[4] - L[3]), 2 * (L[1] - L[0])]
    print(f"   {q:<10} " + ", ".join(f"{a} : {b}" for a, b in v.items()) + f" ; du SDM vers SLX {lr[0]:.2f} ({P1(lr[0]):.3f}), SAR {lr[1]:.2f} ({P2(lr[1]):.3f}), SEM {lr[2]:.2f} ({P2(lr[2]):.3f}) ; SLX contre régression {lr[3]:.2f} ({P2(lr[3]):.3f})"); print("              effet total de l'analphabétisme : " + " ; ".join(f"{n} {float(z['t'][0]):.2f} [{float((z['t']-z['c']*z['se'])[0]):.2f}, {float((z['t']+z['c']*z['se'])[0]):.2f}]" for n, z in zip(NOM, m)))

print("\n4. Le tournoi : 4 000 cartes par vérité"); y = Y["industrie"]; b = np.linalg.lstsq(X, y, rcond=None)[0]; sg = math.sqrt(((y - X @ b) ** 2).mean()); mu = (X @ b)[:, None]; be = b[2]
def monde(W, mu, K, l=0, r=0, th=0): n = len(W); I = np.eye(n); e = sg * h.normal(size=(n, K)); e = np.linalg.solve(I - l * W, e) if l else e; v = mu + th * (W @ (mu - b[0])) + e; return np.linalg.solve(I - r * W, v) if r else v
VER = {"régression": (0, 0, 0, 0), "SLX": (0, 0, 1, 1), "SAR": (0, .5, 0, 2), "SEM": (.5, 0, 0, 3), "SDM": (0, .4, .6, 4)}; TOU = {}; W5 = np.kron(np.eye(5), W); w5 = ATELIER(W5, np.tile(X, (5, 1)))
for n, a, mm, K in ((48, w, mu, 4000), (240, w5, np.tile(mu, (5, 1)), 1000)):
    print(f"   {n} territoires")
    for t, (l, r, th, j) in VER.items():
        u = monde(a.W, mm, K, l, r, th); m = a.tout(u); vrai = be * (1 + th) / (1 - r); k = np.arange(K); T_, S_, C_ = np.array([z["t"] for z in m]), np.array([z["se"] for z in m]), np.array([z["c"] for z in m]); o = {}
        ch = {s: getattr(a, f)(u, m) for s, f in STR.items()} | {"toujours SDM": np.full(K, 4), "toujours régression": np.zeros(K, int), "vérité connue": np.full(K, j)}
        for s, v in ch.items(): e = T_[v, k] - vrai; o[s] = [100 * np.mean(v == j), 100 * np.mean((v == j) | (v == 4)), np.sqrt(np.mean(np.clip(e, -10, 10) ** 2)) / abs(vrai) * 100, np.median(np.abs(e)) / abs(vrai) * 100, 100 * np.mean(np.abs(e) <= C_[v] * S_[v, k]), [100 * np.mean(v == i) for i in range(5)]]
        TOU[n, t] = o; print(f"      vérité {t:<10} (effet total {vrai:.2f}) : " + " ; ".join(f"{s} trouve {q[0]:.0f} %, erreur médiane {q[3]:.0f} %, intervalle juste {q[4]:.0f} %" for s, q in o.items()))
        print("         choix (régression, SLX, SAR, SEM, SDM) : " + " ; ".join(f"{s} " + "/".join(f"{x:.0f}" for x in o[s][5]) for s in STR))

print("\n5. L'analphabétisme baisse de 5 points à Djelfa. Effet en %, selon l'étude et le modèle"); i = nom.index("Djelfa"); dx = np.zeros(N); dx[i] = -.5; CAR = {}
for q in ("PME", "industrie"):
    for j in range(5): z = ETU[q][j]; B = z["B"][:, 0]; r = float(z["r"][0]) if j in (2, 4) else 0; v = np.linalg.solve(np.eye(N) - r * W, B[2] * dx + (B[4] * (W @ dx) if len(B) > 3 else 0)); CAR[q, NOM[j]] = c = 100 * (np.exp(v) - 1); print(f"   {q:<10} {NOM[j]:<10} Djelfa {c[i]:.1f} % ; ses {int(C[i].sum())} voisines, en moyenne {np.mean(c[C[i] > 0]):.1f} % ; les autres {np.mean(c[(C[i] == 0) & (np.arange(N) != i)]):.2f} % ; la voisine la plus touchée : {nom[int(np.argmax(np.where(C[i] > 0, c, -99)))]} {c[C[i] > 0].max():.1f} %")
