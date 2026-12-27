"""ECO5, chapitre 7 : le costume trop ajusté. AIC, BIC, poids, moyenne de modèles. NumPy, environ une minute.
   Depuis la racine du dépôt :  python volumes/ECO5/code/07.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(507); P1 = lambda v: math.erfc(math.sqrt(max(v, 0) / 2)); P2 = lambda v: math.exp(-max(v, 0) / 2); NOM = ("régression", "SLX", "SAR", "SEM", "SDM")
def criteres(L, k, n): L, k = np.asarray(L, float), np.asarray(k, float).reshape(-1, *[1] * (np.ndim(L) - 1)); a = -2 * L + 2 * k; return {"AIC": a, "AICc": a + 2 * k * (k + 1) / (n - k - 1), "BIC": -2 * L + k * math.log(n)}
def poids(c): d = np.exp(-(c - c.min(0)) / 2); return d / d.sum(0)

print("1. Cinq modèles, 100 régions (exemple inventé)"); KP = np.array([4, 6, 5, 5, 7]); L5 = np.array([-140., -133., -138.6, -139.2, -132.4]); MAIN = criteres(L5, KP, 100)
for c in ("AIC", "BIC"): print(f"   {c} : " + " ; ".join(f"{m} {v:.1f} ({w:.3f})" for m, v, w in zip(NOM, MAIN[c], poids(MAIN[c]))))
print("   Ce que vaut chaque prix, comme test : " + " ; ".join(f"AIC, {q} paramètre(s) : seuil {2*q}, erreur {100*p(2*q):.1f} % ; BIC, n = 48 : seuil {q*math.log(48):.2f}, erreur {100*p(q*math.log(48)):.1f} %" for q, p in ((1, P1), (2, P2))) + f" ; BIC, n = 1000, 1 paramètre : {100*P1(math.log(1000)):.2f} %")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10]); XL = np.column_stack([X, W @ X[:, 1:]])
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}


class ATELIER:
    """Estime les cinq modèles sur plusieurs cartes, garde vraisemblance, effet total de la dernière variable et son écart-type."""
    G = np.linspace(-.95, .95, 191)
    KP = np.array([4, 6, 5, 5, 7])                                                                          # nombre de paramètres, variance comprise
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
    def tout(s, Y): a = np.array([0, 0, 1.]); b = np.array([0, 0, 1., 0, 1]); return [s.mco(Y, s.X, a), s.mco(Y, s.XL, b), s.lag(Y, s.X, a), s.sem(Y, a), s.lag(Y, s.XL, b)]
    def note(s, m, Y):                                                                                       # -2 log-vraisemblance (sans la constante 2 pi) des modèles estimés, sur d'autres cartes Y ; paramètres estimés sur les premières
        o = []
        for j, q in enumerate(m):
            r, B, X = q["r"], q["B"], (s.X, s.XL, s.X, s.X, s.XL)[j]; ld = np.interp(r, s.G, s.ld) if j > 1 else 0; U = Y - r * (s.W @ Y) - X @ B + (r * (s.W @ (X @ B)) if j == 3 else 0); s2 = np.exp((2 / s.n) * (ld - q["L"])); o.append(-2 * ld + s.n * np.log(s2) + (U * U).sum(0) / s2 - s.n)
        return np.array(o)
w = ATELIER(W, X); LL = lambda m: np.array([q["L"] for q in m])

print("\n2. Trois études, cinq modèles"); ETU = {}
for q, y in Y.items():
    m = w.tout(y[:, None]); L = LL(m)[:, 0]; L = L - N / 2 * (1 + math.log(2 * math.pi)); c = criteres(L, KP, N); t = np.array([float(z["t"][0]) for z in m]); se = np.array([float(z["se"][0]) for z in m]); ETU[q] = o = dict(L=L, t=t, se=se, c=c, w={k: poids(v) for k, v in c.items()}); print(f"   {q:<10} log-vraisemblance " + ", ".join(f"{n} {v:.2f}" for n, v in zip(NOM, L)))
    for k, v in c.items(): p = o["w"][k]; tm = p @ t; sm = p @ np.sqrt(se ** 2 + (t - tm) ** 2); o["moy", k] = tm, sm; print(f"              {k:<4} : " + ", ".join(f"{n} {a:.1f} ({b:.2f})" for n, a, b in zip(NOM, v, p)) + f" ; effet total moyen {tm:.2f} ({sm:.2f})")

print("\n3. L'optimisme : un modèle se note mieux sur sa carte que sur une carte nouvelle"); y = Y["industrie"]; b = np.linalg.lstsq(X, y, rcond=None)[0]; sg = math.sqrt(((y - X @ b) ** 2).mean()); mu = (X @ b)[:, None]; be = b[2]
def monde(W, mu, K, l=0, r=0, th=0): n = len(W); I = np.eye(n); e = sg * h.normal(size=(n, K)); e = np.linalg.solve(I - l * W, e) if l else e; v = mu + th * (W @ (mu - b[0])) + e; return np.linalg.solve(I - r * W, v) if r else v
W5 = np.kron(np.eye(5), W); w5 = ATELIER(W5, np.tile(X, (5, 1))); mu5 = np.tile(mu, (5, 1)); OPT = {}
for n, a, mm, K in ((48, w, mu, 8000), (240, w5, mu5, 1500)):
    u, v = monde(a.W, mm, K), monde(a.W, mm, K); m = a.tout(u); g = (a.note(m, v) - (-2 * LL(m))).mean(1); OPT[n] = g; cc = 2 * KP + 2 * KP * (KP + 1) / (n - KP - 1); print(f"   {n} territoires : " + " ; ".join(f"{q} {x:.1f} (AIC {2*k}, AICc {z:.1f})" for q, x, k, z in zip(NOM, g, KP, cc)))

print("\n4. Qui choisit le vrai modèle ? Qui prédit le mieux ?"); VER = {"régression": (0, 0, 0, 0), "SLX": (0, 0, 1, 1), "SAR": (0, .5, 0, 2), "SEM": (.5, 0, 0, 3), "SDM": (0, .4, .6, 4)}; TOU = {}; CR = ("AIC", "AICc", "BIC")
for n, a, mm, K in ((48, w, mu, 4000), (240, w5, mu5, 1000)):
    for t, (l, r, th, j) in VER.items():
        u, v = monde(a.W, mm, K, l, r, th), monde(a.W, mm, K, l, r, th); m = a.tout(u); L = LL(m); c = criteres(L, KP, n); nt = a.note(m, v); T_, S_ = np.array([z["t"] for z in m]), np.array([z["se"] for z in m]); C_ = np.array([z["c"] for z in m])[:, None]; vrai = be * (1 + th) / (1 - r); k = np.arange(K); o = {}
        for q in CR:
            s_ = c[q].argmin(0); p = poids(c[q]); tm = (p * T_).sum(0); sm = (p * np.sqrt(S_ ** 2 + (T_ - tm) ** 2)).sum(0); o[q] = dict(ok=100 * np.mean(s_ == j), ch=[100 * np.mean(s_ == i) for i in range(5)], note=(nt[s_, k] - nt[j]).mean(), err=100 * np.median(np.abs(T_[s_, k] - vrai)) / abs(vrai), couv=100 * np.mean(np.abs(T_[s_, k] - vrai) <= C_[s_, 0] * S_[s_, k]), errm=100 * np.median(np.abs(tm - vrai)) / abs(vrai), couvm=100 * np.mean(np.abs(tm - vrai) <= 1.96 * sm))
        TOU[n, t] = o; print(f"   {n:>3}, vérité {t:<10} : " + " ; ".join(f"{q} juste {z['ok']:.0f} % ({'/'.join(f'{x:.0f}' for x in z['ch'])}), note perdue {z['note']:.1f}, erreur {z['err']:.0f} %, intervalle {z['couv']:.0f} % ; moyenne : {z['errm']:.0f} %, {z['couvm']:.0f} %" for q, z in o.items()))

print("\n5. Quand aucun modèle n'est vrai : une variable oubliée en taches, et des effets des voisines faibles"); FAU = {}
for n, a, mm, K in ((48, w, mu, 4000), (240, w5, mu5, 1000)):
    I = np.eye(n); x3 = np.linalg.solve(I - .8 * a.W, h.normal(size=(n, K))); x3 = .7 * sg * (x3 - x3.mean(0)) / x3.std(0); u = monde(a.W, mm, K, 0, .2, .4) + x3; v = monde(a.W, mm, K, 0, .2, .4) + x3; m = a.tout(u); c = criteres(LL(m), KP, n); nt = a.note(m, v); k = np.arange(K); best = nt.mean(1).min(); FAU[n] = {q: (nt[c[q].argmin(0), k].mean() - best, [100 * np.mean(c[q].argmin(0) == i) for i in range(5)]) for q in CR}; FAU[n, "fixe"] = nt.mean(1) - best; print(f"   {n:>3} : note au-dessus du meilleur modèle fixe : " + " ; ".join(f"{q} {z[0]:.2f} ({'/'.join(f'{x:.0f}' for x in z[1])})" for q, z in FAU[n].items()) + " ; toujours le même modèle : " + ", ".join(f"{q} {x:.1f}" for q, x in zip(NOM, FAU[n, "fixe"])))

print("\n6. SAR contre SEM : l'écart de vraisemblance est-il parlant ?"); ECA = {}
for q, y in Y.items():
    m = w.tout(y[:, None]); d = 2 * float(m[2]["L"][0] - m[3]["L"][0]); o = []
    for j in (3, 2): z = m[j]; F = X @ z["B"]; s2 = math.exp((2 / N) * (np.interp(z["r"][0], w.G, w.ld) - z["L"][0])); e = math.sqrt(s2) * h.normal(size=(N, 5000)); A = np.eye(N) - z["r"][0] * W; u = F + np.linalg.solve(A, e) if j == 3 else np.linalg.solve(A, F + e); g = 2 * (w.lag(u, X, np.array([0, 0, 1.]))["L"] - w.sem(u, np.array([0, 0, 1.]))["L"]); o.append(100 * np.mean(g >= d) if j == 3 else 100 * np.mean(g <= d))
    ECA[q] = d, o[0], o[1]; print(f"   {q:<10} écart {d:.2f} en faveur du {'SAR' if d > 0 else 'SEM'} ; un vrai SEM en fait autant dans {o[0]:.0f} % des cartes ; un vrai SAR fait moins dans {o[1]:.0f} %")

print("\n7. Le vainqueur sans une wilaya, W recalculée"); SANS = {}
for q, y in Y.items():
    o = []
    for i in range(N): k = np.arange(N) != i; C1 = C[np.ix_(k, k)]; a = ATELIER(C1 / np.maximum(C1.sum(1, keepdims=True), 1), X[k]); o.append(LL(a.tout(y[k][:, None]))[:, 0])
    SANS[q] = o = np.array(o).T
    for c in ("AIC", "BIC"): g = criteres(o, KP, 47)[c].argmin(0); g0 = int(ETU[q]["c"][c].argmin()); d = [i for i in range(N) if g[i] != g0]; SANS[q, c] = g, g0; print(f"   {q:<10} {c} : vainqueur {NOM[g0]} ; il change sans " + (", ".join(f"{nom[i]} ({NOM[g[i]]})" for i in d) if d else "aucune wilaya"))
