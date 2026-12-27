"""ECO5, chapitre 4 : trois façons de mesurer une colline. Wald, rapport de vraisemblance, facteurs communs. NumPy, environ une minute.
   Depuis la racine du dépôt :  python volumes/ECO5/code/04.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(504); K1, K2 = 3.841459, 5.991465; P1 = lambda v: math.erfc(math.sqrt(max(v, 0) / 2)); P2 = lambda v: math.exp(-v / 2)

print("1. Quatre communes sur une route, y = (6, 4, 1, 1) (exemple inventé) : la distance compte-t-elle ?"); y4 = np.array([6., 4, 1, 1]); x4 = np.array([1., 2, 3, 4]); c = np.polyfit(x4, y4, 1); r0, r1 = y4 - y4.mean(), y4 - np.polyval(c, x4); R2 = 1 - r1 @ r1 / (r0 @ r0); MAIN = dict(s0=r0 @ r0, s1=r1 @ r1, R2=R2, W=4 * R2 / (1 - R2), LR=-4 * math.log(1 - R2), LM=4 * R2, t2=2 * R2 / (1 - R2)); t2 = MAIN["t2"]; MAIN["p"] = 1 - math.sqrt(t2 / (2 + t2))       # loi de Student à 2 degrés
print(f"   sommes des carrés {MAIN['s0']:.1f} et {MAIN['s1']:.1f} ; R2 {R2:.2f} ; Wald {MAIN['W']:.1f}, rapport {MAIN['LR']:.2f}, Lagrange {MAIN['LM']:.2f} ; t2 {t2:.1f}, probabilité exacte {MAIN['p']:.3f}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10]); XL = np.column_stack([X, W @ X[:, 1:]])
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}

class ML:
    """Vraisemblance maximale de la régression, du SAR (ou SDM si X contient les voisines) et du SEM, pour plusieurs cartes à la fois."""
    G = np.linspace(-.98, .98, 393)
    def __init__(s, W, X):
        s.W, s.X = W, X; s.n, s.k = X.shape; I = np.eye(s.n); om = np.linalg.eigvals(W); s.ld = np.log(np.abs(1 - s.G[:, None] * om)).sum(1); s.Q = np.linalg.qr(X)[0]; s.A = np.array([W @ np.linalg.inv(I - r * W) for r in s.G]); s.tr = np.array([np.sum(a * a) + np.sum(a * a.T) - 2 * np.trace(a) ** 2 / s.n for a in s.A]); s.QE = [np.linalg.qr(X - r * (W @ X))[0] for r in s.G]
    def M(s, Y): return Y - s.Q @ (s.Q.T @ Y)
    def reg(s, Y): return -s.n / 2 * np.log((s.M(Y) ** 2).mean(0))
    def choisir(s, L): i = np.clip(L.argmax(0), 1, len(s.G) - 2); j = np.arange(L.shape[1]); a, b, c = L[i - 1, j], L[i, j], L[i + 1, j]; d = np.clip(.5 * (a - c) / (a - 2 * b + c), -1, 1); return i, s.G[i] + d * (s.G[1] - s.G[0]), b - .25 * (a - c) * d      # sommet affiné par une parabole
    def lag(s, Y, cov=True):
        a, c = s.M(Y), s.M(s.W @ Y); r = s.G[:, None]; i, r, L = s.choisir(s.ld[:, None] - s.n / 2 * np.log(((a * a).sum(0) - 2 * r * (a * c).sum(0) + r * r * (c * c).sum(0)) / s.n)); U = Y - r * (s.W @ Y); B = np.linalg.lstsq(s.X, U, rcond=None)[0]; F = s.X @ B; s2 = ((U - F) ** 2).mean(0); o = dict(r=r, L=L, B=B, s2=s2, E=U - F)
        if cov:                                                                                              # information de (b, rho), sigma2 éliminé, puis son inverse
            K, k = Y.shape[1], s.k; H = np.empty_like(F)
            tr = s.tr[i].copy()
            for j in np.unique(i): m = i == j; H[:, m] = s.A[j] @ F[:, m]
            if K == 1: H, tr[0] = s.exact(r[0], F)                                                                # une seule carte : calcul au sommet exact
            J = np.zeros((K, k + 1, k + 1)); J[:, :k, :k] = (s.X.T @ s.X)[None] / s2[:, None, None]; J[:, :k, k] = J[:, k, :k] = (s.X.T @ H / s2).T; J[:, k, k] = tr + (H * H).sum(0) / s2; o["V"] = np.linalg.inv(J); o["W"] = r ** 2 / o["V"][:, k, k]
        return o
    def exact(s, r, F): a = s.W @ np.linalg.inv(np.eye(s.n) - r * s.W); return a @ F, np.sum(a * a) + np.sum(a * a.T) - 2 * np.trace(a) ** 2 / s.n
    def sem(s, Y):
        WY = s.W @ Y; S = np.empty((len(s.G), Y.shape[1]))
        for j, r in enumerate(s.G): U = Y - r * WY; q = s.QE[j].T @ U; S[j] = (U * U).sum(0) - (q * q).sum(0)
        i, l, L = s.choisir(s.ld[:, None] - s.n / 2 * np.log(S / s.n)); return dict(r=l, L=L, W=l ** 2 * (s.tr[i] if len(l) > 1 else s.exact(l[0], Y)[1]))
    def lm(s, Y): E = s.M(Y); s2 = (E * E).mean(0); G = s.M(s.W @ (Y - E)); T = np.sum(s.W ** 2) + np.sum(s.W * s.W.T); return dict(err=((E * (s.W @ E)).sum(0) / s2) ** 2 / T, lag=((E * (s.W @ Y)).sum(0) / s2) ** 2 / (T + (G * G).sum(0) / s2))
def facteurs(o, forme=0):                                                                                    # Wald : theta + rho b = 0 (forme 0), theta / b + rho = 0 (1), b + theta / rho = 0 (2)
    b, th, r = o["B"][1:3], o["B"][3:5], o["r"]; K = len(r); g = th + r * b if forme == 0 else th / b + r if forme == 1 else b + th / r; J = np.zeros((K, 2, 6))
    for j in (0, 1): J[:, j, 1 + j], J[:, j, 3 + j], J[:, j, 5] = ((r, 1, b[j]) if forme == 0 else (-th[j] / b[j] ** 2, 1 / b[j], 1) if forme == 1 else (1, 1 / r, -th[j] / r ** 2))
    return np.einsum("ik,kij,jk->k", g, np.linalg.inv(J @ o["V"] @ J.transpose(0, 2, 1)), g)
m, d = ML(W, X), ML(W, XL)

print("\n2. Trois mesures de la même colline"); ETU = {}
for q, y in Y.items():
    y = y[:, None]; L0 = m.reg(y); l, a, e = m.lm(y), m.lag(y), m.sem(y); ETU[q] = {"SAR": [float(v[0]) for v in (a["r"], l["lag"], 2 * (a["L"] - L0), a["W"])], "SEM": [float(v[0]) for v in (e["r"], l["err"], 2 * (e["L"] - L0), e["W"])]}
    F = y - m.M(y); u = F + math.sqrt(float((m.M(y) ** 2).mean())) * h.normal(size=(N, 9999)); z0, zl, za, ze = m.reg(u), m.lm(u), m.lag(u), m.sem(u); SIM = {"SAR": (zl["lag"], 2 * (za["L"] - z0), za["W"]), "SEM": (zl["err"], 2 * (ze["L"] - z0), ze["W"])}
    for k, v in ETU[q].items(): v += [(1 + (z >= w).sum()) / 10000 for z, w in zip(SIM[k], v[1:4])]
    for k, v in ETU[q].items(): print(f"   {q:<10} {k} : paramètre {v[0]:.2f} (largeur {abs(v[0])/math.sqrt(v[3]):.2f}) ; Lagrange {v[1]:5.2f} ({P1(v[1]):.3f}), rapport {v[2]:5.2f} ({P1(v[2]):.3f}), Wald {v[3]:5.2f} ({P1(v[3]):.3f}) ; probabilités simulées {v[4]:.3f}, {v[5]:.3f}, {v[6]:.3f}")

print("\n3. Le SEM est-il un SDM simplifié ? Facteurs communs : theta = - rho b, deux contraintes"); FAC = {}; S = lambda r, u: np.linalg.solve(np.eye(N) - r * W, u)
for q, y in Y.items():
    y = y[:, None]; o, e, a = d.lag(y), m.sem(y), m.lag(y, False); lr = 2 * (o["L"] - e["L"]); w = [float(facteurs(o, f)[0]) for f in (0, 1, 2)]; l = e["r"][0]; B = np.eye(N) - l * W; bb = np.linalg.lstsq(B @ X, B @ y, rcond=None)[0]; u = B @ (y - X @ bb); sg = math.sqrt(float((u * u).mean())); Z = X @ bb + S(l, sg * h.normal(size=(N, 4999))); sim = 2 * (d.lag(Z, False)["L"] - m.sem(Z)["L"])
    FAC[q] = dict(rho=float(o["r"][0]), b=o["B"][1:3, 0], th=o["B"][3:5, 0], att=-o["r"][0] * o["B"][1:3, 0], lr=float(lr[0]), w=w, p=(1 + (sim >= lr).sum()) / 5000, sar=float(2 * (o["L"] - a["L"])[0]), slx=float(2 * (o["L"] - d.reg(y))[0])); f = FAC[q]
    print(f"   {q:<10} SDM : rho {f['rho']:.2f} ; b {f['b'].round(2)}, theta {f['th'].round(2)}, attendu si SEM {f['att'].round(2)} ; rapport {f['lr']:.2f} (p {P2(f['lr']):.3f}, simulée {f['p']:.3f}) ; Wald, trois écritures : " + ", ".join(f"{v:.2f} ({P2(v):.3f})" for v in w) + f" ; vers le SAR {f['sar']:.2f} ({P2(f['sar']):.3f}), vers le SLX {f['slx']:.2f} ({P1(f['slx']):.3f})")

print("\n4. Fausses alertes et puissance, seuil de 5 %, 48 wilayas, 5 000 cartes"); K = 5000; y = Y["industrie"]; b = np.linalg.lstsq(X, y, rcond=None)[0]; s = math.sqrt(((y - X @ b) ** 2).mean()); mu = (X @ b)[:, None]
def monde(K, l=0, r=0, th=0, W=W, mu=mu): n = len(mu); A = np.eye(n); e = s * h.normal(size=(n, K)); e = np.linalg.solve(A - l * W, e) if l else e; v = mu + th * (W @ (mu - b[0])) + e; return np.linalg.solve(A - r * W, v) if r else v
c = lambda v, k=K1: 100 * float(np.mean(v > k)); TAI = {}
for n, l, r in (("rien", 0, 0), ("erreurs 0,5", .5, 0), ("influence 0,5", 0, .5)):
    u = monde(K, l, r); L0 = m.reg(u); q, a, e = m.lm(u), m.lag(u), m.sem(u); A, E = 2 * (a["L"] - L0), 2 * (e["L"] - L0); TAI[n] = [c(q["lag"]), c(A), c(a["W"]), c(q["err"]), c(E), c(e["W"])]; o = [100 * np.mean((a["W"] >= A) & (A >= q["lag"])), 100 * np.mean((e["W"] >= E) & (E >= q["err"]))]; TAI[n] += o; print(f"   {n:<14} SAR : Lagrange {TAI[n][0]:.1f} %, rapport {TAI[n][1]:.1f} %, Wald {TAI[n][2]:.1f} % | SEM : {TAI[n][3]:.1f} %, {TAI[n][4]:.1f} %, {TAI[n][5]:.1f} % | l'ordre Wald, rapport, Lagrange est respecté dans {o[0]:.0f} % et {o[1]:.0f} % des cartes")

print("\n5. Le test des facteurs communs : part des cartes où le SEM est refusé"); FCT = {}; W10 = np.kron(np.eye(5), W); X10 = np.tile(X, (5, 1)); m10, d10 = ML(W10, X10), ML(W10, np.column_stack([X10, W10 @ X10[:, 1:]])); mu10 = np.tile(mu, (5, 1))
for n, l, r, th in (("SEM, 0", 0, 0, 0), ("SEM, 0,5", .5, 0, 0), ("SEM, 0,8", .8, 0, 0), ("SAR, 0,3", 0, .3, 0), ("SAR, 0,5", 0, .5, 0), ("SAR, 0,8", 0, .8, 0), ("SLX", 0, 0, 1)):
    v = []
    for mm, dd, w, mm0, k in ((m, d, W, mu, K), (m10, d10, W10, mu10, 1000)): u = monde(k, l, r, th, W=w, mu=mm0); o = dd.lag(u); v += [c(2 * (o["L"] - mm.sem(u)["L"]), K2)] + [c(facteurs(o, f), K2) for f in (0, 1, 2)]
    FCT[n] = v; print(f"   vérité {n:<9} 48 territoires : rapport {v[0]:.0f} %, Wald {v[1]:.0f} %, {v[2]:.0f} %, {v[3]:.0f} % ; 240 territoires : rapport {v[4]:.0f} %, Wald {v[5]:.0f} %, {v[6]:.0f} %, {v[7]:.0f} %")

PFC = {}
for q, y in Y.items():                                                                                       # si le SAR estimé était vrai, refuserait-on le SEM ?
    a = m.lag(y[:, None], False); u = S(a["r"][0], X @ a["B"] + math.sqrt(a["s2"][0]) * h.normal(size=(N, 4000))); PFC[q] = c(2 * (d.lag(u, False)["L"] - m.sem(u)["L"]), K2); print(f"   {q:<10} si le SAR estimé était vrai, le SEM serait refusé dans {PFC[q]:.0f} % des cartes")

print("\n6. Qui paie la contrainte ? Part de chaque wilaya dans le rapport de vraisemblance"); CON = {}
for q, y in Y.items():
    y = y[:, None]; o, e = d.lag(y), m.sem(y); l = e["r"][0]; B = np.eye(N) - l * W; bb = np.linalg.lstsq(B @ X, B @ y, rcond=None)[0]; u = (B @ (y - X @ bb))[:, 0]; pt = lambda e, r: -.5 * np.log((e * e).mean()) - e * e / (2 * (e * e).mean()) + np.log(np.abs(1 - r * np.linalg.eigvals(W))).sum() / N; g = 2 * (pt(o["E"][:, 0], o["r"][0]) - pt(u, l)); CON[q] = g; i = np.argsort(-g); print(f"   {q:<10} total {g.sum():.2f} ; paient le plus : " + ", ".join(f"{nom[j]} {g[j]:.1f}" for j in i[:5]) + " ; y gagnent : " + ", ".join(f"{nom[j]} {g[j]:.1f}" for j in i[-3:][::-1]))
