"""ECO6, chapitre 5 : l'ombre. Les marges d'erreur des effets : la droite, les tirages, le recul. NumPy, moins d'une minute.
   Depuis la racine du dépôt :  python volumes/ECO6/code/05.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(605); np.set_printoptions(precision=3, suppress=True); inv = np.linalg.inv; Q95 = 1.959964 ** 2

print("1. À la main : beta = 3 (écart-type 0,6), rho = 0,5 (écart-type 0,1), sans covariance (exemple inventé)")
def recul(b, r, vb, vr, c=0.): a = (1 - r) ** 2 - Q95 * vr; m = b * (1 - r) + Q95 * c; k = b * b - Q95 * vb; q = m * m - a * k; return ((m - math.sqrt(q)) / a, (m + math.sqrt(q)) / a) if a > 0 and q > 0 else (-math.inf, math.inf)
se = math.sqrt((.6 / .5) ** 2 + (3 * .1 / .25) ** 2); t = h.normal(3, .6, 10 ** 6) / (1 - h.normal(.5, .1, 10 ** 6)); MAIN = dict(se=se, droite=(6 - 1.96 * se, 6 + 1.96 * se), tirages=tuple(np.quantile(t, [.025, .975])), recul=recul(3, .5, .36, .01))
print(f"   total 6 ; écart-type par la droite {se:.2f} ; " + " ; ".join(f"{k} de {v[0]:.2f} à {v[1]:.2f}" for k, v in MAIN.items() if k != "se"))
OMB = {r: ((3 / (1 - r + .1)), 3 / (1 - r), 3 / (1 - r - .1)) for r in (0, .5, .8)}; print("   rho plus ou moins 0,1 : " + " ; ".join(f"rho {r} : total {v[1]:.1f}, de {v[0]:.1f} à {v[2]:.1f}" for r, v in OMB.items()))

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10]); XL = np.column_stack([X, W @ X[:, 1:]])
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}
I = np.eye(N); om = np.linalg.eigvals(W).real; GR = np.linspace(-.95, .985, 388); LD = np.log(1 - np.outer(GR, om)).sum(1); inv1 = 1 / (1 - np.outer(GR, om)); VB, QB = inv1.mean(1), (om * inv1).mean(1)     # moyennes des diagonales de V et de VW
def pentes(r, m, j, e):
    """Le vecteur a tel que l'effet moyen de la variable j soit a'b, pour r donné. e : direct, indirect ou total."""
    r = np.asarray(r, float); u = 1 / (1 - np.multiply.outer(r, om)); v, q, t = u.mean(-1), (om * u).mean(-1), 1 / (1 - r); a = np.zeros(r.shape + (3 if m == "SAR" else 5,)); d, k = (v, q) if e == "direct" else (t, t) if e == "total" else (t - v, t - q); a[..., j] = d
    if m == "SDM": a[..., j + 2] = k
    return a
class Modele:
    def __init__(s, m): s.m = m; s.Z = X if m == "SAR" else np.column_stack([X, W @ X[:, 1:]]); s.A = inv(s.Z.T @ s.Z); s.P = s.A @ s.Z.T
    def profil(s, Y):
        """Pour chaque rho de la grille : pentes et somme des carrés. Une colonne de Y par carte."""
        s.B0, s.B1 = s.P @ Y, s.P @ (W @ Y); u, v = Y - s.Z @ s.B0, W @ Y - s.Z @ s.B1; s.S = (u * u).sum(0) - 2 * np.outer(GR, (u * v).sum(0)) + np.outer(GR ** 2, (v * v).sum(0)); L = LD[:, None] - N / 2 * np.log(s.S); k = np.clip(L.argmax(0), 1, len(GR) - 2); c = np.arange(Y.shape[1]); p, q, z = L[k - 1, c], L[k, c], L[k + 1, c]; d = .5 * (p - z) / (p - 2 * q + z); s.r = GR[k] + d * (GR[1] - GR[0]); s.Lm = q - .25 * (p - z) * d; s.b = s.B0 - s.r * s.B1; s.s2 = ((Y - s.r * (W @ Y) - s.Z @ s.b) ** 2).mean(0); return s
    def cov(s, k=0):
        G = W @ inv(I - s.r[k] * W); q = G @ s.Z @ s.b[:, k]; K = s.Z.shape[1]; v = s.s2[k]; J = np.zeros((K + 2, K + 2)); J[:K, :K] = s.Z.T @ s.Z / v; J[:K, K] = J[K, :K] = s.Z.T @ q / v; J[K, K] = np.sum(G * G.T) + np.sum(G * G) + q @ q / v; J[K, K + 1] = J[K + 1, K] = np.trace(G) / v; J[K + 1, K + 1] = N / 2 / v ** 2; return inv(J)[:K + 1, :K + 1]
    def effet(s, j, e, k=0): return float(pentes(s.r[k], s.m, j, e) @ s.b[:, k])
    def droite(s, j, e, k=0, C_=None):
        C_ = s.cov(k) if C_ is None else C_; a = pentes(s.r[k], s.m, j, e); d = 1e-5; g = np.r_[a, (pentes(s.r[k] + d, s.m, j, e) - pentes(s.r[k] - d, s.m, j, e)) @ s.b[:, k] / 2 / d]; return math.sqrt(g @ C_ @ g)
    def tire(s, k=0, R=100000, C_=None): z = h.multivariate_normal(np.r_[s.b[:, k], s.r[k]], s.cov(k) if C_ is None else C_, R); return z[abs(z[:, -1]) < 1]
    def LR(s, j, e, c):
        """Rapport de vraisemblance pour « l'effet vaut c », toutes les cartes à la fois. À rho donné, la contrainte sur les pentes est linéaire.
           On ajoute les rho où l'effet vaut c sans rien contraindre : utile pour l'indirect, qui s'annule en rho = 0."""
        a = pentes(GR, s.m, j, e); v = np.einsum("ij,jk,ik->i", a, s.A, a); f = a @ s.B0 - GR[:, None] * (a @ s.B1) - c; L = LD[:, None] - N / 2 * np.log(s.S); p, q = f[:-1], f[1:]; t = p / np.where(p == q, 1, p - q); return 2 * (s.Lm - np.maximum((L - N / 2 * np.log1p(f * f / v[:, None] / s.S)).max(0), np.where(p * q <= 0, L[:-1] + t * (L[1:] - L[:-1]), -np.inf).max(0)))
    def bornes(s, j, e):
        c0 = s.effet(j, e); o = []
        for sg in (-1, 1):
            p = .02
            while s.LR(j, e, c0 + sg * p)[0] < Q95 and p < 1e3: p *= 1.5
            a, b = 0, p
            for _ in range(40): q = (a + b) / 2; a, b = (q, b) if s.LR(j, e, c0 + sg * q)[0] < Q95 else (a, q)
            o.append(c0 + sg * b if p < 1e3 else sg * math.inf)
        return tuple(o)
MOD = {(q, m): Modele(m).profil(y[:, None]) for q, y in Y.items() for m in ("SAR", "SDM")}; EFFETS = ("direct", "indirect", "total"); TAB = {}
print("2. L'analphabétisme, 10 points : trois intervalles à 95 %")
for (q, m), M in MOD.items():
    K = M.cov(); z = M.tire(C_=K); print(f"   {q}, {m} : rho {M.r[0]:.3f} ({math.sqrt(K[-1, -1]):.2f}), beta {M.b[2, 0]:.3f} ({math.sqrt(K[2, 2]):.2f})")
    for e in EFFETS: c = M.effet(2, e); s_ = M.droite(2, e, C_=K); t = (pentes(z[:, -1], m, 2, e) * z[:, :-1]).sum(1); TAB[q, m, e] = x = dict(c=c, se=s_, droite=(c - 1.96 * s_, c + 1.96 * s_), tirages=tuple(np.quantile(t, [.025, .975])), recul=M.bornes(2, e), LR0=float(M.LR(2, e, 0)[0])); print(f"      {e:<8} {c:+.2f} | " + " | ".join(f"{k} {x[k][0]:+.2f} à {x[k][1]:+.2f}" for k in ("droite", "tirages", "recul")) + f" | z de la droite {c/s_:+.2f} ; LR pour 0 : {x['LR0']:.2f}")

print("\n3. Le même zéro, trois étoiles : SAR de l'industrie"); M = MOD["industrie", "SAR"]; K = M.cov(); print("   z de beta %.2f ; z du direct %.2f ; de l'indirect %.2f ; du total %.2f ; racine du LR pour chacun : " % (M.b[2, 0] / math.sqrt(K[2, 2]), *(TAB["industrie", "SAR", e]["c"] / TAB["industrie", "SAR", e]["se"] for e in EFFETS)) + ", ".join(f"{math.sqrt(TAB['industrie', 'SAR', e]['LR0']):.2f}" for e in EFFETS) + f" ; z de rho {M.r[0]/math.sqrt(K[-1, -1]):.2f}, racine du LR {math.sqrt(2*(M.Lm[0]-np.interp(0, GR, (LD - N/2*np.log(M.S[:, 0]))))):.2f}")

print("\n4. Les intervalles tiennent-ils parole ? 4 000 cartes par ligne, SAR vrai, pentes de l'industrie"); COUV = {}; R = 4000; s0 = math.sqrt(M.s2[0]); bv = M.b[:, 0].copy()
def simule(beta, rho, R=R, X_=X): b = bv.copy(); b[2] = beta; return inv(I - rho * W) @ ((X_ @ b)[:, None] + s0 * h.normal(size=(N, R)))
for rho in (0., .3, .524, .8):
    S_ = Modele("SAR").profil(simule(bv[2], rho)); ok = {e: np.zeros(3) for e in ("indirect", "total")}; vrai = {e: float(pentes(rho, "SAR", 2, e) @ bv) for e in ok}
    for k in range(R):
        K = S_.cov(k); z = S_.tire(k, 2000, K)
        for e in ok: c = S_.effet(2, e, k); ok[e][0] += abs(c - vrai[e]) < 1.96 * S_.droite(2, e, k, K); u = np.quantile((pentes(z[:, -1], "SAR", 2, e) * z[:, :-1]).sum(1), [.025, .975]); ok[e][1] += u[0] < vrai[e] < u[1]
    for e in ok: ok[e][2] = (S_.LR(2, e, vrai[e]) < Q95).sum()
    COUV[rho] = {e: 100 * v / R for e, v in ok.items()}; print(f"   rho {rho:.2f} (moyenne trouvée {S_.r.mean():.2f}) : " + " ; ".join(f"{e} : droite {v[0]:.1f}, tirages {v[1]:.1f}, recul {v[2]:.1f} %" for e, v in COUV[rho].items()))

print("\n5. L'étoile de l'indirect : à quelle fréquence la voit-on ? 4 000 cartes par ligne"); ETO = {}
for be, rho in ((0, 0), (0, .524), (bv[2], 0), (bv[2], .3), (bv[2], .524)):
    S_ = Modele("SAR").profil(simule(be, rho)); n_ = np.zeros(4)
    for k in range(R): K = S_.cov(k); n_[0] += abs(S_.effet(2, "indirect", k)) > 1.96 * S_.droite(2, "indirect", k, K); z = S_.tire(k, 2000, K); u = np.quantile((pentes(z[:, -1], "SAR", 2, "indirect") * z[:, :-1]).sum(1), [.025, .975]); n_[1] += u[0] > 0 or u[1] < 0
    n_[2] = (S_.LR(2, "indirect", 0) > Q95).sum(); n_[3] = (S_.LR(2, "total", 0) > Q95).sum(); ETO[be != 0, rho] = 100 * n_ / R; print(f"   beta {be:+.2f}, rho {rho:.2f} : droite {100*n_[0]/R:.1f} %, tirages {100*n_[1]/R:.1f} %, recul {100*n_[2]/R:.1f} % ; beta seul {100*n_[3]/R:.1f} %")

print("\n6. La taille est floue. Et le classement ? 20 000 tirages, SAR de l'industrie"); z = M.tire(R=20000); emploi = par_code(lire("pme/industrie_2014.csv"), "emploi"); w = emploi / emploi.sum(); l_, U = np.linalg.eig(W); Ui = inv(U); col = lambda p, r: ((p @ U) / (1 - np.multiply.outer(r, l_)) @ Ui).real; RG = {}
for n, p in (("une wilaya, une voix", np.ones(N) / N), ("selon les emplois", w)):
    c = col(p, z[:, -1]); g = -10 * z[:, 2:3] * c; o = np.argsort(-c, axis=1); best = np.argsort(-col(p, M.r)[0]); top = np.array([(o[:, :5] == i).any(1).mean() for i in range(N)]); prem = np.bincount(o[:, 0], minlength=N) / len(o); q = np.quantile(g, [.025, .5, .975], axis=0); RG[n] = dict(best=best, top=top, prem=prem, q=q); print(f"   {n} : première : " + ", ".join(f"{nom[i]} {100*prem[i]:.0f} %" for i in np.argsort(-prem)[:3]) + " ; dans les cinq premières : " + ", ".join(f"{nom[i]} {100*top[i]:.0f} %" for i in np.argsort(-top)[:7]) + f" ; effet de {nom[best[0]]} : de {q[0, best[0]]:.2f} à {q[2, best[0]]:.2f} %")
print(f"   part des tirages où rho > 0 : {100*(z[:, -1] > 0).mean():.1f} %")
