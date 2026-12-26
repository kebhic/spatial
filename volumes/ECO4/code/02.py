"""ECO4, chapitre 2 : le maximum de vraisemblance d'un SAR. NumPy seul, moins d'une minute.
   Depuis la racine du dépôt :  python volumes/ECO4/code/02.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=2, suppress=True)

class SAR:
    """Vraisemblance d'un SAR sur une carte fixe. Les résultats Y peuvent contenir plusieurs cartes, une par colonne."""
    def __init__(s, W, X):
        s.W, s.X, s.n, s.k = W, X, len(W), X.shape[1]; s.I = np.eye(s.n); s.Q = np.linalg.qr(X)[0]; s.M = s.I - s.Q @ s.Q.T; s.om = np.linalg.eigvals(W).real; s.min = max(-.999, 1 / s.om.min() + .001)
        s.G = np.linspace(s.min, .999, 1500); s.ld = np.log(1 - s.G[:, None] * s.om).sum(1); s.t1 = (s.om / (1 - s.G[:, None] * s.om)).sum(1); s.ta = np.interp(s.G, s.G[::10], [np.sum(s.M * s.A(r).T) for r in s.G[::10]])
    def A(s, r): return s.W @ np.linalg.inv(s.I - r * s.W)
    def restes(s, Y): V = s.W @ Y; return Y - s.Q @ (s.Q.T @ Y), V - s.Q @ (s.Q.T @ V)
    def profil(s, Y):
        """Log-vraisemblance profilée, une ligne par valeur de rho, une colonne par carte (constante omise)."""
        a, b = s.restes(Y); aa, ab, bb = (a * a).sum(0), (a * b).sum(0), (b * b).sum(0); r = s.G[:, None]; return s.ld[:, None] - s.n / 2 * np.log(aa - 2 * r * ab + r * r * bb)
    def sommet(s, Y): L = s.profil(Y); i = np.clip(L.argmax(0), 1, len(s.G) - 2); c = np.arange(L.shape[1]); u, v, w = L[i - 1, c], L[i, c], L[i + 1, c]; return s.G[i] + (s.G[1] - s.G[0]) * (u - w) / (2 * (u - 2 * v + w))
    def ajuste(s, Y):
        """Équation ajustée pour les petites cartes : e1'(e0 - rho e1) = S/(n-k) tr(M W V)."""
        a, b = s.restes(Y); aa, ab, bb = (a * a).sum(0), (a * b).sum(0), (b * b).sum(0); r = s.G[:, None]; g = ab - r * bb - (aa - 2 * r * ab + r * r * bb) / (s.n - s.k) * s.ta[:, None]; i = np.clip((g > 0).sum(0) - 1, 0, len(s.G) - 2); c = np.arange(g.shape[1]); return s.G[i] + (s.G[1] - s.G[0]) * g[i, c] / (g[i, c] - g[i + 1, c])
    def pentes(s, y, r): z = y - r * s.W @ y; b = np.linalg.lstsq(s.X, z, rcond=None)[0]; return b, ((z - s.X @ b) ** 2).mean()
    def info(s, r, b, s2): A = s.A(r); m = s.M @ A @ s.X @ b; return m @ m / s2, np.sum(A * A.T) + np.sum(A * A) - 2 * np.trace(A) ** 2 / s.n
    def intervalle(s, y): L = s.profil(y[:, None])[:, 0]; m = L.argmax(); d = L - L.max() + 1.9207; return np.interp(0, d[:m + 1], s.G[:m + 1]), np.interp(0, -d[m:], s.G[m:])

print("1. Deux communes, y = (2, 1), sans variable ni constante (exemple inventé)")
t = np.arange(-.9999, 1, .0001); L2 = np.log((1 - t ** 2) / (5 - 8 * t + 5 * t ** 2)); DEUX = t[L2.argmax()], 4 / 5
for r in (0, .25, .5, .75): print(f"   rho {r:.2f} : ln dét {math.log(1 - r * r):6.2f} ; S {5 - 8 * r + 5 * r * r:.2f} ; log-vraisemblance {math.log((1 - r * r) / (5 - 8 * r + 5 * r * r)):6.2f}")
print(f"   sommet {DEUX[0]:.2f} ; moindres carrés {DEUX[1]:.2f}")

D = "donnees/"
def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T], [q["wilaya"] for q in T]; N = 48
pop, urb, ana = (np.array([float(q[k]) for q in T]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); X = np.column_stack([np.ones(N), urb / 10, ana / 10]); Z = SAR(W, X)
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}

print("\n2. Trois études : estimation et marges de rho"); ETU = {}
for q, y in Y.items():
    r = Z.sommet(y[:, None])[0]; b, s2 = Z.pentes(y, r); sig, geo = Z.info(r, b, s2); se = 1 / math.sqrt(sig + geo); h = 1e-3; f = lambda v: np.interp(v, Z.G, Z.profil(y[:, None])[:, 0]); g = lambda v: np.log(1 - v * Z.om).sum() - N / 2 * math.log(Z.pentes(y, v)[1]); ob = 1 / math.sqrt(-(g(r + h) - 2 * g(r) + g(r - h)) / h ** 2); lo, hi = Z.intervalle(y); LR = 2 * (g(r) - g(0)); aj = Z.ajuste(y[:, None])[0]
    A = np.diag(Z.A(r)); a, e1 = Z.restes(y[:, None]); c = e1[:, 0] * (a - r * e1)[:, 0] / s2 - A; ETU[q] = dict(r=r, b=b, s2=s2, se=se, obs=ob, wald=(r - 1.96 * se, r + 1.96 * se), prof=(lo, hi), LR=LR, part=sig / (sig + geo), aj=aj, c=c, sig=sig, geo=geo); o = np.argsort(-c)
    print(f"   {q:<10} rho {r:.3f} ; écart-type {se:.3f} (information) ou {ob:.3f} (courbure) ; Wald [{r-1.96*se:.2f} ; {r+1.96*se:.2f}] ; profil [{lo:.2f} ; {hi:.2f}] ; LR de rho = 0 {LR:.2f} ; information : signal {sig:.1f}, carte {geo:.1f} ; ajusté {aj:.2f}")
    print("              tirent vers le haut :", ", ".join(f"{nom[i]} {c[i]:.2f}" for i in o[:4]), "; vers le bas :", ", ".join(f"{nom[i]} {c[i]:.2f}" for i in o[::-1][:4]), f"; somme {c.sum():.3f}")
def sans(y, i):
    """rho qui annule la somme des contributions quand on retire celle de la wilaya i."""
    a, b = (q[:, 0] for q in Z.restes(y[:, None])); lo, hi = -.9, .99
    for _ in range(40): r = (lo + hi) / 2; e = a - r * b; g = (b * e / (e @ e / N) - np.diag(Z.A(r)))[~np.isin(np.arange(N), i)].sum(); lo, hi = (r, hi) if g > 0 else (lo, r)
    return r
GS = ("Illizi", "Adrar", "Tamanrasset"); SANS = {n: sans(Y["industrie"], [nom.index(n)]) for n in ("Bechar", "Alger")}; SANS["eau"] = sans(Y["eau"], [nom.index(n) for n in GS])
print(f"   sans le terme de Bechar, industrie {SANS['Bechar']:.2f} ; sans Alger {SANS['Alger']:.2f} ; eau, sans Illizi, Adrar et Tamanrasset {SANS['eau']:.2f}")

print("\n3. Que valent ces marges avec 48 wilayas ? 20 000 cartes par valeur, pentes et variance de l'industrie"); SIM = {}; h = np.random.default_rng(402); K = 20000; e = ETU["industrie"]
PAS = np.linspace(-.99, .99, 199)
def essai(Z, b, s2, r, K):
    Y = np.linalg.solve(Z.I - r * Z.W, (Z.X @ b)[:, None] + math.sqrt(s2) * h.normal(size=(Z.n, K))); res = []
    if not hasattr(Z, "geo"): Z.geo, Z.MA = [], []; [(Z.geo.append(np.sum(A * A.T) + np.sum(A * A) - 2 * np.trace(A) ** 2 / Z.n), Z.MA.append(Z.M @ A @ Z.X)) for A in map(Z.A, PAS)]; Z.geo, Z.MA = np.array(Z.geo), np.array(Z.MA)
    def wald(y, m, dl): B = np.linalg.lstsq(Z.X, y - m * (Z.W @ y), rcond=None)[0]; S = ((y - m * (Z.W @ y) - Z.X @ B) ** 2).sum(0) / dl; i = np.clip(np.rint((m + .99) / .01).astype(int), 0, 198); return abs(m - r) * np.sqrt((np.einsum("jab,bj->aj", Z.MA[i], B) ** 2).sum(0) / S + Z.geo[i]) < 1.96
    for d in range(0, K, 500):
        y = Y[:, d:d + 500]; L = Z.profil(y); m, a = Z.sommet(y), Z.ajuste(y); p = 2 * (L.max(0) - np.array([np.interp(r, Z.G, l) for l in L.T])) < 3.8415; pics = ((L[1:-1] > L[:-2]) & (L[1:-1] >= L[2:])).sum(0); res.append((m, a, wald(y, m, Z.n), p, wald(y, a, Z.n - Z.k), pics))
    m, a, w, p, u, pics = [np.concatenate(q) for q in zip(*res)]; return dict(ml=m.mean(), dml=m.std(), aj=a.mean(), daj=a.std(), wald=100 * w.mean(), prof=100 * p.mean(), waj=100 * u.mean(), pics=pics.max())
def dire(t, q): print(f"   {t} : vraisemblance {q['ml']:.3f} (dispersion {q['dml']:.3f}), ajustée {q['aj']:.3f} ({q['daj']:.3f}) ; intervalles justes : Wald {q['wald']:.1f} %, profil {q['prof']:.1f} %, ajustée {q['waj']:.1f} % ; sommets par carte, au plus {q['pics']}")
for r in (0, .3, .5, .8): SIM[r] = essai(Z, e["b"], e["s2"], r, K); dire(f"rho {r:.1f}", SIM[r])

print("\n4. Des cartes plus grandes : damiers, rho = 0,5, beta = 1, sigma = 1, 4 000 cartes"); GRAND = {}
def damier(c):
    I = np.arange(c * c).reshape(c, c); Q = np.zeros((c * c, c * c))
    for a, b in ((I[:, 1:], I[:, :-1]), (I[1:], I[:-1])): Q[a.ravel(), b.ravel()] = Q[b.ravel(), a.ravel()] = 1
    return Q / Q.sum(1, keepdims=True)
for c in (7, 12, 20): n = c * c; U = SAR(damier(c), np.column_stack([np.ones(n), h.normal(size=(n, 2))])); GRAND[n] = essai(U, np.array([0, 1, 1.]), 1., .5, 4000); dire(f"{n:>3} territoires", GRAND[n])
