"""ECO7, chapitre 5 : le jardin du voisin. Durbin spatial en panel. NumPy, quelques secondes.
   Depuis la racine du dépôt :  python volumes/ECO7/code/05.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(705); np.set_printoptions(precision=3, suppress=True); GR = np.linspace(-.9, .95, 1851); inv = np.linalg.inv
def tare(z): return z - z.mean(0) - z.mean(1, keepdims=True) + z.mean()

print("1. Quatre jardins en ligne A - B - C - D : ce qui change d'un jour à l'autre (exemple inventé)"); W4 = np.array([[0, 1, 0, 0], [.5, 0, .5, 0], [0, .5, 0, .5], [0, 0, 1, 0]]); x4 = np.array([4, 0, 2, 0.]); v4 = W4 @ x4; y4 = 1 + 2 * x4 + v4; c = lambda z: z - z.mean()
N4 = c(x4) @ c(y4) / (c(x4) @ c(x4)); K4 = c(x4) @ c(v4) / (c(x4) @ c(x4)); print(f"   eau versée {x4}, eau des voisins {v4}, herbe {y4} ; pente si l'on oublie les voisins {N4:.2f} = 2 + 1 x ({K4:.2f})")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom, zone = [q["code"] for q in T0], [q["wilaya"] for q in T0], np.array([q["zone"] for q in T0]); N = 48; pop = np.array([float(q["population"]) for q in T0]); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); I = np.eye(N); LC = np.log(1 - np.outer(GR, np.linalg.eigvals(W).real)).sum(1) - np.log(1 - GR)
PM = {(q["periode"], q["code"]): float(q["pme"]) for q in lire("pme/pme_48.csv")}; J = {(q["periode"], q["code"]): float(q["projets"]) for q in lire("pme/ansej_48.csv")}; DA = sorted({k[0] for k in J}); E = np.zeros((12, N))
for q in lire("eau/credits_48.csv"): E[int(q["annee"]) - 2006, code.index(q["code"])] += float(q["consommation_kda"])
par = lambda d, P: np.log(1000 * np.array([[d[a, k] for k in code] for a in P]) / pop); PME = par(PM, [f"{a}-12" for a in range(2003, 2023)]); EAU = np.log(1000 * E / pop); pm = lambda s: PME[3 + s:15 + s]          # PME des années 2006 à 2017, décalées de s ans
def ajuste(Y, XS, echo=True, commun=False):
    """Effets fixes de wilaya et de date, vraisemblance corrigée (chapitre 4). commun = True impose theta = -rho beta (erreurs spatiales)."""
    T = len(Y); d = (N - 1) * (T - 1); y, v = tare(Y).ravel(), tare(Y @ W.T).ravel(); Z = np.column_stack([tare(x).ravel() for x in XS])
    if commun: V = np.column_stack([tare(x @ W.T).ravel() for x in XS]); S = np.array([np.linalg.lstsq(Z - r * V, y - r * v, rcond=None)[1][0] for r in GR]); l = (T - 1) * LC - d / 2 * np.log(S); return dict(l=float(l.max()), r=float(GR[l.argmax()]))
    G, L = (GR, LC) if echo else (np.zeros(1), np.zeros(1)); A = np.linalg.pinv(Z); b0, b1 = A @ y, A @ v; u, w = y - Z @ b0, v - Z @ b1; l = (T - 1) * L - d / 2 * np.log(u @ u - 2 * G * (u @ w) + G ** 2 * (w @ w)); k = l.argmax(); ok = G[2 * (l[k] - l) < 3.8415]; e = u - G[k] * w; Q = inv(Z.T @ Z); s = (Z * e[:, None]).reshape(T, N, -1).sum(0); V = Q @ (s.T @ s) @ Q * N / (N - 1)
    return dict(l=float(l[k]), r=float(G[k]), a=float(ok[0]), c=float(ok[-1]), b=b0 - G[k] * b1, V=V, se=np.sqrt(np.diag(V)))

print("\n2. Deux études, trois modèles : effets de wilaya et de date"); ETU = {"eau": (pm(0), EAU), "ansej": (par(PM, DA), par(J, DA))}; MOD, LR = {}, {}
for n, (y, x) in ETU.items():
    wx = x @ W.T; m = MOD[n] = dict(SAR=ajuste(y, [x]), SLX=ajuste(y, [x, wx], False), SDM=ajuste(y, [x, wx]), SEM=ajuste(y, [x], commun=True)); LR[n] = {k: 2 * (m["SDM"]["l"] - m[k]["l"]) for k in ("SAR", "SLX", "SEM")}
    for k in ("SAR", "SLX", "SDM"): q = m[k]; print(f"   {n:<6}{k} rho {q['r']:.2f} (de {q['a']:.2f} à {q['c']:.2f}) ; moi {q['b'][0]:.3f} ({q['se'][0]:.3f})" + (f" ; voisines {q['b'][1]:.3f} ({q['se'][1]:.3f}), t = {q['b'][1]/q['se'][1]:.1f}" if len(q["b"]) > 1 else ""))
    print(f"   {n:<6}fermer un canal, LR : theta = 0 {LR[n]['SAR']:.1f} ; rho = 0 {LR[n]['SLX']:.1f} ; theta = -rho beta {LR[n]['SEM']:.1f}")

print("\n3. Les effets de l'eau : 10 % de crédits en plus, en % de PME")
def effets(r, b, t=0.): S = inv(I - r * W) @ (b * I + t * W); d = np.trace(S) / N; return np.array([d, S.sum() / N - d, S.sum() / N])
EFF = {}
for k in ("SAR", "SDM"):
    q = MOD["eau"][k]; sr = (q["c"] - q["a"]) / 3.92; tir = np.array([effets(min(max(r, -.9), .95), *b) for r, b in zip(q["r"] + sr * h.normal(size=2000), h.multivariate_normal(q["b"], q["V"], 2000))]); EFF[k] = 10 * np.vstack([effets(q["r"], *q["b"]), np.quantile(tir, [.025, .975], axis=0)]); e = EFF[k]; print(f"   {k} : " + " ; ".join(f"{n} {e[0, i]:.2f} (de {e[1, i]:.2f} à {e[2, i]:.2f})" for i, n in enumerate(("direct", "indirect", "total"))))

print("\n4. L'horloge : les crédits d'eau des voisines, et les PME d'avant ou d'après (sans écho)")
HOR = {s: ajuste(pm(s), [EAU, EAU @ W.T], False) for s in range(-3, 4)}
for s, q in HOR.items(): print(f"   PME {'la même année' if s == 0 else f'{abs(s)} an(s) ' + ('AVANT' if s < 0 else 'après')} : voisines {q['b'][1]:.3f} ({q['se'][1]:.3f}), t = {q['b'][1]/q['se'][1]:.1f}")

print("\n5. Le mélange : on donne à chaque wilaya l'histoire des crédits d'une autre"); K = 4000; b0 = HOR[0]["b"][1]; ty = tare(pm(0)).ravel()
def vite(X):
    """Même calcul que ajuste(..., echo=False), en plus rapide."""
    Z = np.column_stack([tare(X).ravel(), tare(X @ W.T).ravel()]); Q = inv(Z.T @ Z); b = Q @ (Z.T @ ty); s = (Z * (ty - Z @ b)[:, None]).reshape(12, N, 2).sum(0); return b[1], b[1] / math.sqrt((Q @ (s.T @ s) @ Q)[1, 1] * N / (N - 1))
MEL = np.array([vite(EAU[:, h.permutation(N)]) for _ in range(K)]); PV = 100 * (np.abs(MEL[:, 0]) >= abs(b0)).mean(); FAU = 100 * (np.abs(MEL[:, 1]) > 2.01).mean(); print(f"   {K} cartes mélangées : un coefficient aussi grand dans {PV:.1f} % ; une étoile (|t| > 2,01) dans {FAU:.0f} % ; dispersion {MEL[:, 0].std():.3f}")

print("\n6. Chaque wilaya a sa pente dans le temps"); Tm = np.arange(12) - 5.5
def sans(z, k):
    z = tare(z)
    if k == "zones":
        for u in np.unique(zone): z[:, zone == u] -= z[:, zone == u].mean(1, keepdims=True)
    if k == "tendances": z = z - np.outer(Tm, Tm @ z / (Tm @ Tm))
    return z
def reg(k, s=0):
    y, x, v = (sans(z, k) for z in (pm(s), EAU, EAU @ W.T))
    if k == "différences": y, x, v = (c1 - c1.mean(1, keepdims=True) for c1 in (np.diff(z, axis=0) for z in (pm(s), EAU, EAU @ W.T)))
    Z = np.column_stack([x.ravel(), v.ravel()]); Q = inv(Z.T @ Z); b = Q @ Z.T @ y.ravel(); g = (Z * (y.ravel() - Z @ b)[:, None]).reshape(len(y), N, 2).sum(0); return b, np.sqrt(np.diag(Q @ g.T @ g @ Q) * N / (N - 1))
ROB = {k: reg(k) for k in ("base", "zones", "tendances", "différences")}
for k, (b, s) in ROB.items(): print(f"   {k:<12} moi {b[0]:.3f} ({s[0]:.3f}) ; voisines {b[1]:.3f} ({s[1]:.3f}), t = {b[1]/s[1]:.1f}")
HP = {s: reg("tendances", s) for s in range(-3, 4)}; print("   l'horloge, avec une pente par wilaya : " + " ; ".join(f"{s:+d} an(s) {b[1]:.3f} (t = {b[1]/e[1]:.1f})" for s, (b, e) in HP.items()))
def mele(s, R=4000):
    """Avec une pente par wilaya : part des cartes mélangées qui donnent un coefficient aussi grand."""
    y, n = sans(pm(s), "tendances").ravel(), 0
    for _ in range(R): X = EAU[:, h.permutation(N)]; Z = np.column_stack([sans(z, "tendances").ravel() for z in (X, X @ W.T)]); n += abs(np.linalg.solve(Z.T @ Z, Z.T @ y)[1]) >= abs(HP[s][0][1])
    return 100 * n / R
PP = mele(1); print(f"   un an après, avec une pente par wilaya : le mélange fait aussi bien dans {PP:.0f} % des cas")
DEM = {n: c(z[6:].mean(0) - z[:6].mean(0)) for n, z in (("moi", EAU), ("voisines", EAU @ W.T), ("PME", pm(0)))}; print(f"   de 2006-2011 à 2012-2017 : corrélation des PME avec les crédits des voisines {np.corrcoef(DEM['voisines'], DEM['PME'])[0, 1]:.2f}, avec ses propres crédits {np.corrcoef(DEM['moi'], DEM['PME'])[0, 1]:.2f}")
sx, sv = tare(EAU).std(), tare(EAU @ W.T).std(); print(f"   écart-type du reste : mes crédits {sx:.2f}, ceux des voisines {sv:.2f}")
