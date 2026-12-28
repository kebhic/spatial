"""ECO7, chapitre 1 : l'album de famille. Des coupes répétées au panel. NumPy, quelques secondes.
   Depuis la racine du dépôt :  python volumes/ECO7/code/01.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(701); np.set_printoptions(precision=3, suppress=True)
def parts(L):
    """L : années en lignes, wilayas en colonnes. Moyenne, écart permanent de chaque wilaya, écart commun de chaque année, reste."""
    m = L.mean(); a, b = L.mean(0) - m, L.mean(1) - m; return m, a, b, L - m - a - b[:, None]
def etages(L): m, a, b, e = parts(L); s = np.array([len(L) * (a @ a), L.shape[1] * (b @ b), (e ** 2).sum()]); return s / s.sum()
pente = lambda y, x: float((y * x).sum() / (x * x).sum())

print("1. Deux communes, trois années (exemple inventé)"); X2, Y2 = np.array([[1, 5], [2, 6], [3, 7.]]), np.array([[5, 9], [4, 8], [3, 7.]]); c = lambda z: z - z.mean()
B2 = pente(c(Y2.mean(0)), c(X2.mean(0))); W2 = pente(Y2 - Y2.mean(0), X2 - X2.mean(0)); P2 = pente(c(Y2), c(X2)); po = 3 * (c(X2.mean(0)) ** 2).sum() / (c(X2) ** 2).sum(); print(f"   pente entre les communes {B2:.2f}, dans chaque commune {W2:.2f}, tout mélangé {P2:.3f} = {po:.3f} x {B2:.0f} + {1-po:.3f} x {W2:.0f}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10]); XL = np.column_stack([X, W @ X[:, 1:]])
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
R0 = lire("pme/pme_48.csv"); AN = {"PME": list(range(2003, 2023)), "eau": list(range(2006, 2018))}; PME = np.array([par_code([q for q in R0 if q["periode"] == f"{a}-12"], "pme") for a in AN["PME"]]); EAU = np.zeros((12, N))
for q in lire("eau/credits_48.csv"): EAU[int(q["annee"]) - 2006, code.index(q["code"])] += float(q["consommation_kda"])
PAN = {"PME": np.log(1000 * PME / pop), "eau": np.log(1000 * EAU / pop)}; om = np.linalg.eigvals(W).real; GR = np.linspace(-.9, .95, 1851); LD = np.log(1 - np.outer(GR, om)).sum(1)
def moran(z): z = z - z.mean(); return float(z @ W @ z / (z @ z))

print("2. Trois étages : où sont les différences ?"); ETA = {k: etages(L) for k, L in PAN.items()}
for k, L in PAN.items(): e = 100 * ETA[k]; print(f"   {k:<4} {L.shape[0]} années x 48 = {L.size} ; entre wilayas {e[0]:.1f} %, entre années {e[1]:.1f} %, le reste {e[2]:.1f} %")
print("   PME pour 1 000 habitants, pays : " + ", ".join(f"{a} : {1000*PME[a-2003].sum()/pop.sum():.1f}" for a in (2003, 2012, 2022)))

print("\n3. Vingt photos : l'indice de Moran et la pente de l'analphabétisme, année par année"); MOR = {k: [moran(z) for z in L] for k, L in PAN.items()}; PE = np.array([np.linalg.lstsq(X, z, rcond=None)[0] for z in PAN["PME"]]); ET = {k: parts(L) for k, L in PAN.items()}
for k in PAN: print(f"   {k:<4} Moran : " + ", ".join(f"{a} {m:.2f}" for a, m in list(zip(AN[k], MOR[k]))[::3]) + f" ; écart permanent {moran(ET[k][1]):.2f} ; reste, en moyenne {np.mean([moran(z) for z in ET[k][3]]):.2f} ; variation d'une année à l'autre, en moyenne {np.mean([moran(z) for z in np.diff(PAN[k], axis=0)]):.2f}")
print("   PME, pente pour 10 points d'analphabétisme : " + ", ".join(f"{a} {p[2]:.2f}" for a, p in list(zip(AN['PME'], PE))[::3]) + f", 2022 {PE[-1, 2]:.2f}")

print("\n4. Crédits d'eau et PME, 2006 à 2017 : quatre pentes pour une question"); y, x = PAN["PME"][3:15], PAN["eau"]; (_, ay, by, ey), (_, ax, bx, ex) = parts(y), parts(x); px = etages(x); PEN = dict(tout=pente(c(y), c(x)), entre=pente(ay, ax), annees=pente(by, bx), reste=pente(ey, ex)); print("   " + " ; ".join(f"{k} {v:.3f}" for k, v in PEN.items()) + f" ; poids {px.round(3)} ; somme pondérée {px @ [PEN['entre'], PEN['annees'], PEN['reste']]:.3f}")

print("\n5. 960 lignes, mais combien d'informations ? PME et analphabétisme, effets d'année"); T = 20; Lp = PAN["PME"]; Yc = (Lp - Lp.mean(1, keepdims=True)).T.ravel()                  # wilaya par wilaya
def deux(x, Yc=Yc, T=T):
    """Pente d'une variable fixe dans le temps, avec deux écarts-types : 960 lignes indépendantes, ou 48 wilayas."""
    x = x - x.mean(); X_ = np.repeat(x, T); q = X_ @ X_; b = X_ @ Yc / q; u = Yc - b * X_; s1 = math.sqrt(u @ u / (len(u) - T - 1) / q); g = (X_ * u).reshape(N, T).sum(1); return b, s1, math.sqrt(N / (N - 1) * (g @ g)) / q, u
b0, s1, s2, u = deux(ana / 10); U = u.reshape(N, T); r = ((U.sum(1) ** 2).sum() - (U ** 2).sum()) / (T - 1) / (U ** 2).sum(); print(f"   pente {b0:.3f} ; écart-type naïf {s1:.3f}, par wilaya {s2:.3f}, rapport {s2/s1:.1f} ; ressemblance d'une année à l'autre r = {r:.2f} ; formule : racine(1 + 19 r) = {math.sqrt(1+(T-1)*r):.1f} ; lignes utiles {N*T/(1+(T-1)*r):.0f} sur {N*T}")
K = 10000; PL = np.array([deux(h.normal(size=N))[:3] for _ in range(K)]); PLA = 100 * np.array([(abs(PL[:, 0]) > 1.96 * PL[:, 1]).mean(), (abs(PL[:, 0]) > 2.01 * PL[:, 2]).mean()]); print(f"   {K} variables tirées au hasard, sans aucun lien : étoile à 5 % dans {PLA[0]:.0f} % des cas (naïf), {PLA[1]:.1f} % (par wilaya)")

print("\n6. Le SAR des 20 années ensemble : I_T x W"); Zt = np.column_stack([urb / 10, ana / 10]); Zt = Zt - Zt.mean(0)
def sar(L):
    y = L - L.mean(1, keepdims=True); v = L @ W.T; v = v - v.mean(1, keepdims=True); Pz = Zt @ np.linalg.pinv(Zt); M = lambda a, b_: (a * b_).sum() - len(a) * a.mean(0) @ Pz @ b_.mean(0); S = M(y, y) - 2 * GR * M(y, v) + GR ** 2 * M(v, v); l = len(L) * LD - L.size / 2 * np.log(S); return float(GR[l.argmax()])
RT = [sar(z[None]) for z in Lp]; ENS = sar(Lp); print("   rho année par année : " + ", ".join(f"{a} {q:.2f}" for a, q in list(zip(AN['PME'], RT))[::3]) + f", 2022 {RT[-1]:.2f} ; toutes ensemble {ENS:.2f}")
