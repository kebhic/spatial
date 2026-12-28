"""ECO7, chapitre 2 : la balance du marché. Effets fixes de territoire et d'année. NumPy, quelques secondes.
   Depuis la racine du dépôt :  python volumes/ECO7/code/02.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(702); np.set_printoptions(precision=3, suppress=True); inv = np.linalg.inv; CHOIX = ((0, 0), (1, 0), (0, 1), (1, 1)); NOMS = ("aucun", "wilaya", "date", "wilaya et date")
def tare(z, i=1, t=1):
    """z : dates en lignes, territoires en colonnes. Retire la moyenne de chaque territoire (i) et de chaque date (t)."""
    z = z - z.mean()
    if i: z = z - z.mean(0)
    if t: z = z - z.mean(1, keepdims=True)
    return z

print("1. Trois communes, trois années : y = 2 x + commune + année (exemple inventé)"); X3 = np.array([[3, 4, 8], [2, 5, 8], [4, 9, 11.]]); Y3 = 2 * X3 + np.array([30, 18, 0]) + np.array([[0], [0], [6]]); P3 = [float((tare(X3, *c) * tare(Y3, *c)).sum() / (tare(X3, *c) ** 2).sum()) for c in CHOIX]
print("   y, année par année :", *Y3.astype(int).tolist()); print("   pente : " + ", ".join(f"{n} {p:.2f}" for n, p in zip(NOMS, P3))); print("   x taré :", *tare(X3).astype(int).tolist(), "; y taré :", *tare(Y3).astype(int).tolist())

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); GR = np.linspace(-.9, .95, 1851); LD = np.log(1 - np.outer(GR, np.linalg.eigvals(W).real)).sum(1)
def tableau(f, k): R = lire(f); d = {(q["periode"], q["code"]): float(q[k]) for q in R}; P = sorted({q["periode"] for q in R}); return P, d
DA, d = tableau("pme/ansej_48.csv", "projets"); _, p = tableau("pme/pme_48.csv", "pme"); X, Y = (np.log(1000 * np.array([[q[a, c] for c in code] for a in DA]) / pop) for q in (d, p)); T = len(DA)
def moran(z): z = z - z.mean(); return float(z @ W @ z / (z @ z))
def etages(L): e, a, b = tare(L), L.mean(0) - L.mean(), L.mean(1) - L.mean(); s = np.array([len(L) * a @ a, N * b @ b, (e ** 2).sum()]); return 100 * s / s.sum()

print(f"\n2. Projets ANSEJ (cumul) et PME, {T} dates de {DA[0]} à {DA[-1]}, 48 wilayas : {X.size} lignes"); print(f"   entre wilayas, entre dates, reste, en % : ANSEJ {etages(X).round(1)}, PME {etages(Y).round(1)}")
def mco(Y, X, i, t):
    """Pente, écart-type par bloc de wilaya, reste."""
    x, y = tare(X, i, t), tare(Y, i, t); q = (x * x).sum(); b = (x * y).sum() / q; u = y - b * x; return float(b), math.sqrt(N / (N - 1) * ((x * u).sum(0) ** 2).sum()) / q, u
def sar(Y, X, i, t):
    """SAR à effets fixes par maximum de vraisemblance : on calcule W y, puis on tare. Rend rho, son intervalle à 95 %, beta, LR(rho = 0)."""
    y, v = tare(Y, i, t).ravel(), tare(Y @ W.T, i, t).ravel()
    if X is None: b0 = b1 = 0; u, w = y, v
    else: x = tare(X, i, t).ravel(); b0, b1 = x @ y / (x @ x), x @ v / (x @ x); u, w = y - b0 * x, v - b1 * x
    l = len(Y) * LD - y.size / 2 * np.log(u @ u - 2 * GR * (u @ w) + GR ** 2 * (w @ w)); k = l.argmax(); ok = GR[2 * (l[k] - l) < 3.8415]; return float(GR[k]), ok[0], ok[-1], float(b0 - GR[k] * b1), 2 * (l[k] - l[np.abs(GR).argmin()])
MC, SA = [mco(Y, X, *c) for c in CHOIX], [sar(Y, X, *c) for c in CHOIX]
for n, m, s in zip(NOMS, MC, SA): print(f"   effets : {n:<14} pente {m[0]:.2f} (écart-type par wilaya {m[1]:.3f}) ; SAR : rho {s[0]:.2f} (de {s[1]:.2f} à {s[2]:.2f}), pente {s[3]:.2f}")
k = [i for i, a in enumerate(DA) if a != "2015-12"]; S15 = mco(Y[k], X[k], 1, 1), sar(Y[k], X[k], 1, 1); DI = mco(np.diff(Y, axis=0), np.diff(X, axis=0), 0, 1); print(f"   sans fin 2015 (rupture dans les PME) : pente {S15[0][0]:.2f} ({S15[0][1]:.3f}), rho {S15[1][0]:.2f} ; en différences d'une date à l'autre : pente {DI[0]:.2f} ({DI[1]:.3f})")

print("\n3. Les effets de wilaya, retrouvés après coup"); r, b = SA[3][0], SA[3][3]; m = (Y - r * Y @ W.T - b * X).mean(0); MU = m - m.mean(); o = np.argsort(MU); print(f"   indice de Moran des effets {moran(MU):.2f} ; corrélation avec l'analphabétisme {np.corrcoef(MU, ana)[0, 1]:.2f} ; avec le niveau moyen des PME {np.corrcoef(MU, Y.mean(0))[0, 1]:.2f}")
print("   les plus forts : " + ", ".join(f"{nom[i]} {MU[i]:+.2f}" for i in o[::-1][:4]) + " ; les plus faibles : " + ", ".join(f"{nom[i]} {MU[i]:+.2f}" for i in o[:4]))

print("\n4. Un monde sans aucun écho : les vrais visages et la vraie lumière des PME, plus un reste au hasard"); a, bt = Y.mean(0) - Y.mean(), Y.mean(1, keepdims=True) - Y.mean(); se = math.sqrt((tare(Y) ** 2).sum() / 47 / (T - 1)); K = 4000
def essais(tire, i, t, K=K): s = [sar(tire(), None, i, t) for _ in range(K)]; return float(np.mean([q[0] for q in s])), 100 * float(np.mean([q[4] > 3.8415 for q in s])), 100 * float(np.mean([q[0] >= SA[3][0] for q in s]))
FE = [essais(lambda: a + bt + se * h.normal(size=(T, N)), *c, K if c == (1, 1) else 200) for c in CHOIX]
for n, f in zip(NOMS, FE): print(f"   effets : {n:<14} rho moyen {f[0]:.2f} ; étoile à 5 % dans {f[1]:.0f} % des essais")
an = np.array([int(q[:4]) + int(q[5:]) / 12 for q in DA]); L9 = np.linalg.cholesky(.9 ** np.abs(an[:, None] - an)); IN = essais(lambda: L9 @ h.normal(size=(T, N)), 1, 1); print(f"   même monde, mais le reste garde 90 % d'une année à l'autre ; effets wilaya et date : rho moyen {IN[0]:.2f}, étoile dans {IN[1]:.0f} % des essais ; rho d'au moins {SA[3][0]:.2f} dans {IN[2]:.1f} %")

print("\n5. Une petite erreur de mesure sur les projets (vraie pente fixée à 0,50)"); sx = math.sqrt((tare(X) ** 2).mean()); ER = {}
for q in (.05, .10, .20):
    z = np.array([[mco(.5 * X, X + q * h.normal(size=X.shape), *c)[0] for c in ((0, 0), (1, 1))] for _ in range(400)]).mean(0); ER[q] = z; print(f"   erreur de {100*q:.0f} % : pente sans effet {z[0]:.2f}, avec les deux effets {z[1]:.2f} ; formule {.5 * sx**2 / (sx**2 + q*q*47*(T-1)/48/T):.2f}")
print(f"   écart-type du reste des projets {sx:.3f}")
