"""ECO6, chapitre 8 : la loupe. Lire et présenter des effets sur une carte. NumPy, quelques secondes.
   Depuis la racine du dépôt :  python volumes/ECO6/code/08.py"""
import csv, json, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(608); np.set_printoptions(precision=3, suppress=True); inv = np.linalg.inv; Q95 = 1.959964 ** 2
def quantiles(v, k=5): o = np.argsort(np.argsort(v, kind="stable"), kind="stable"); return o * k // len(v)
def egales(v, k=5, bas=None): a = v.min() if bas is None else bas; return np.clip(((v - a) / (v.max() - a) * k).astype(int), 0, k - 1)
def naturelles(v, k=5):
    """Fisher-Jenks : les classes dont l'intérieur est le plus homogène."""
    o = np.argsort(v, kind="stable"); x = v[o]; n = len(x); a, b = np.r_[0, x.cumsum()], np.r_[0, (x * x).cumsum()]; sc = lambda i, j: b[j] - b[i] - (a[j] - a[i]) ** 2 / (j - i)
    F = np.full((k + 1, n + 1), np.inf); F[0, 0] = 0; G = np.zeros((k + 1, n + 1), int)
    for c in range(1, k + 1):
        for j in range(c, n + 1): z = [F[c - 1, i] + sc(i, j) for i in range(c - 1, j)]; q = int(np.argmin(z)); F[c, j], G[c, j] = z[q], q + c - 1
    r = np.zeros(n, int); j = n
    for c in range(k, 0, -1): i = G[c, j]; r[o[i:j]] = c - 1; j = i
    return r
def loupe(v, c, k=5): return ((c.max() - c.min()) / (k - 1)) / ((v.max() - v.min()) / v.max())

print("1. Six communes, deux variables (exemple inventé)"); A6, B6 = np.array([100, 101, 102, 103, 104, 105.]), np.array([5, 20, 40, 60, 80, 100.])
for n, v in (("presque égales", A6), ("très différentes", B6)): print(f"   {n} : quantiles {quantiles(v, 3)}, loupe {loupe(v, quantiles(v, 3), 3):.1f} ; à partir de zéro {egales(v, 3, 0)}, loupe {loupe(v, egales(v, 3, 0), 3):.1f}")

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
M = Modele("SAR").profil(Y["industrie"][:, None]); r = float(M.r[0]); be = M.b[:, 0]; V = inv(I - r * W); s = C.sum(1); emploi = par_code(lire("pme/industrie_2014.csv"), "emploi"); j = nom.index("Djelfa")
CAR = {"Garde (direct)": -10 * be[2] * np.diag(V), "Reçoit (indirect)": -10 * be[2] * (V.sum(1) - np.diag(V)), "Envoie (indirect)": -10 * be[2] * (V.sum(0) - np.diag(V)), "Reçoit de Djelfa": -10 * be[2] * V[:, j]}
print("2. Quatre cartes de l'industrie, un point d'analphabétisme en moins, en % : la loupe"); LOU = {}
for n, v in CAR.items():
    L = {k: loupe(v, c) for k, c in (("quantiles", quantiles(v)), ("égales", egales(v)), ("naturelles", naturelles(v)), ("depuis zéro", egales(v, bas=0)))}; LOU[n] = v.min(), v.max(), L; print(f"   {n:<18} de {v.min():.2f} ({nom[v.argmin()]}) à {v.max():.2f} ({nom[v.argmax()]}), écart {100*(1-v.min()/v.max()):.0f} % ; loupe : " + ", ".join(f"{k} {x:.1f}" for k, x in L.items()))
u = -10 * be[1] * np.diag(V); print(f"   carte du direct en quantiles, urbanisation et analphabétisme : {(quantiles(abs(u)) == quantiles(CAR['Garde (direct)'])).sum()} wilayas sur 48 de la même couleur ; avec beta = 0,001 : {(quantiles(.001*np.diag(V)) == quantiles(np.diag(V))).sum()}")

print("\n3. Les mêmes nombres, quatre découpages : ce que chaque wilaya envoie"); v = CAR["Envoie (indirect)"]; DEC = {"quantiles": quantiles(v), "égales": egales(v), "naturelles": naturelles(v), "depuis zéro": egales(v, bas=0)}; H = {}
for k, c in DEC.items(): H[k] = 1 - sum(((v[c == q] - v[c == q].mean()) ** 2).sum() for q in set(c)) / ((v - v.mean()) ** 2).sum(); print(f"   {k:<12} effectifs {np.bincount(c, minlength=5)} ; homogénéité {100*H[k]:.0f} % ; Alger classe {c[nom.index('Alger')]+1}, Djelfa {c[j]+1}, Béjaïa {c[nom.index('Bejaia')]+1}")
ks = list(DEC); T = np.array([DEC[k] for k in ks]); print(f"   même couleur dans les quatre : {(T == T[0]).all(0).sum()} wilayas ; les deux plus éloignés : " + max((f"{100*(DEC[a] != DEC[c]).mean():.0f} % changent entre {a} et {c}" for i, a in enumerate(ks) for c in ks[i+1:]), key=lambda z: int(z.split()[0])))

print("\n4. L'encre : les grandes wilayas du Sud")
def aire(d): t = 0; P = [[tuple(map(float, q.split())) for q in p.replace("Z", "").split("L") if q.strip()] for p in d.split("M")[1:]]; return abs(sum(a[0] * b[1] - b[0] * a[1] for z in P for a, b in zip(z, z[1:] + z[:1])) / 2)
K = {q["c"]: q for q in json.load(open("js/carte.json", encoding="utf8"))["wilayas"]}; sur = np.array([aire(K[c]["d"]) for c in code]); sur /= sur.sum(); pp = pop / pop.sum(); ee = emploi / emploi.sum(); o = np.argsort(-sur)
for k in (3, 6, 10): print(f"   les {k} plus grandes : {100*sur[o[:k]].sum():.0f} % de la carte, {100*pp[o[:k]].sum():.1f} % des habitants, {100*ee[o[:k]].sum():.1f} % de l'emploi industriel ({', '.join(nom[i] for i in o[:k])})")
q = np.argsort(sur); n50 = int(np.searchsorted(pp[q].cumsum(), .5)) + 1; print(f"   Alger : {100*sur[nom.index('Alger')]:.2f} % de la carte, {100*pp[nom.index('Alger')]:.0f} % des habitants ; les {n50} plus petites : {100*sur[q[:n50]].sum():.0f} % de la carte, {100*pp[q[:n50]].sum():.0f} % des habitants")
TOT = -10 * be[2] / (1 - r); JOB = TOT / 100 * emploi; o = np.argsort(-JOB); print(f"   si les 48 wilayas changent : +{TOT:.1f} % partout ; en emplois : " + ", ".join(f"{nom[i]} {JOB[i]:.0f}" for i in o[:3]) + " ... " + ", ".join(f"{nom[i]} {JOB[i]:.0f}" for i in o[-2:]) + f" ; total {JOB.sum():.0f}")

print("\n5. Montrer le doute : un point en moins à Djelfa, 20 000 tirages"); z = M.tire(R=20000); l_, U = np.linalg.eig(W); Ui = inv(U); eff = -10 * z[:, 2:3] * ((U[None] / (1 - z[:, -1][:, None, None] * l_)) @ Ui[:, j]).real; SEUIL = .5; PR = (eff > SEUIL).mean(0); QT = np.quantile(eff, [.025, .975], axis=0); pt = CAR["Reçoit de Djelfa"]
print(f"   chance que l'effet dépasse {SEUIL} % : plus de 95 % : {(PR > .95).sum()} wilayas ({', '.join(nom[i] for i in np.flatnonzero(PR > .95))}) ; de 50 à 95 % : {((PR > .5) & (PR <= .95)).sum()} ; de 5 à 50 % : {((PR > .05) & (PR <= .5)).sum()} ({', '.join(nom[i] for i in np.flatnonzero((PR > .05) & (PR <= .5)))}) ; moins de 5 % : {(PR <= .05).sum()}")
print("   " + " ; ".join(f"{n} : {pt[nom.index(n)]:.2f} %, de {QT[0, nom.index(n)]:.2f} à {QT[1, nom.index(n)]:.2f}, chance {100*PR[nom.index(n)]:.0f} %" for n in ("Laghouat", "Medea", "Tiaret", "M’sila", "Illizi", "Alger") if n in nom))

print("\n6. Les couleurs en gris : clarté de 0 (noir) à 100 (blanc)")
def clarte(c): x = [int(c[i:i + 2], 16) / 255 for i in (1, 3, 5)]; x = [t / 12.92 if t <= .04045 else ((t + .055) / 1.055) ** 2.4 for t in x]; y = .2126 * x[0] + .7152 * x[1] + .0722 * x[2]; return 116 * y ** (1 / 3) - 16 if y > .008856 else 903.3 * y
PAL = {"une seule teinte": ["#F7F9F7", "#D3E6E9", "#9CC8D0", "#5FA3AE", "#25717F"], "arc-en-ciel": ["#0000FF", "#00FFFF", "#00FF00", "#FFFF00", "#FF0000"], "deux teintes": ["#C9500F", "#F3B08A", "#F7F9F7", "#8FC3CC", "#0B6170"]}; CLA = {k: [clarte(c) for c in p] for k, p in PAL.items()}
for k, c in CLA.items(): print(f"   {k:<17} " + ", ".join(f"{x:.0f}" for x in c))
