"""ECO7, chapitre 3 : les copies et les correcteurs. Effets aléatoires. NumPy, une minute.
   Depuis la racine du dépôt :  python volumes/ECO7/code/03.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(703); np.set_printoptions(precision=3, suppress=True); inv = np.linalg.inv
def demi(z, f, dates=True):
    """Tare partielle : on retire la part 1 - f de la moyenne de chaque territoire (en colonnes), puis la moyenne de chaque date (en lignes)."""
    z = z - (1 - f) * z.mean(0); return z - (z.mean(1, keepdims=True) if dates else z.mean())
pente = lambda x, y: float((x * y).sum() / (x * x).sum())

print("1. Trois correcteurs, deux copies chacun (exemple inventé)"); X3, Y3 = np.array([[1, 3, 5], [3, 5, 7.]]), np.array([[6, 8, 10], [10, 12, 14.]]); H = lambda f: pente(demi(X3, f, False), demi(Y3, f, False)); c = lambda z: z - z.mean()
B3 = pente(c(X3.mean(0)), c(Y3.mean(0))); print(f"   chez un même correcteur {H(0):.2f} ; entre correcteurs {B3:.2f} ; tout mélangé {H(1):.2f} ; demi-tare {H(.5):.2f}"); print("   x après la demi-tare :", *(X3 - X3.mean(0) / 2).T.tolist(), "; y :", *(Y3 - Y3.mean(0) / 2).T.tolist())

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); GR = np.linspace(-.9, .95, 1851); LD = np.log(1 - np.outer(GR, np.linalg.eigvals(W).real)).sum(1); PHI = np.exp(np.linspace(math.log(.005), 0, 1200))
def tableau(f, k): R = lire(f); d = {(q["periode"], q["code"]): float(q[k]) for q in R}; return sorted({q["periode"] for q in R}), d
DA, d = tableau("pme/ansej_48.csv", "projets"); _, p = tableau("pme/pme_48.csv", "pme"); X, Y = (np.log(1000 * np.array([[q[a, c] for c in code] for a in DA]) / pop) for q in (d, p))
def moran(z): z = z - z.mean(); return float(z @ W @ z / (z @ z))
def alea(Y, XS, echo=False, F=PHI):
    """Effets aléatoires de territoire, effets fixes de date, avec ou sans écho : maximum de vraisemblance. f = racine(se2 / (T sm2 + se2))."""
    T = len(Y); G, L = (GR, LD) if echo else (np.zeros(1), np.zeros(1)); XS = [np.broadcast_to(x, Y.shape) for x in XS]; WY = Y @ W.T; o = None; prof = []
    for f in F:
        Z = np.column_stack([demi(x, f).ravel() for x in XS]); y, v = demi(Y, f).ravel(), demi(WY, f).ravel(); A = np.linalg.pinv(Z); b0, b1 = A @ y, A @ v; u, w = y - Z @ b0, v - Z @ b1; S = u @ u - 2 * G * (u @ w) + G ** 2 * (w @ w); l = T * L - y.size / 2 * np.log(S) + N * math.log(f); k = l.argmax(); prof.append(l[k])
        if o is None or l[k] > o["l"]:
            e = u - G[k] * w; s = (Z * e[:, None]).reshape(T, N, -1).sum(0); Q = inv(Z.T @ Z); s2 = S[k] / y.size; o = dict(l=float(l[k]), f=float(f), r=float(G[k]), b=b0 - G[k] * b1, se=np.sqrt(np.diag(Q @ (s.T @ s) @ Q) * N / (N - 1)), V=Q * s2, s2=float(s2), sm2=float(s2 * (1 / f ** 2 - 1) / T))
    o["prof"] = np.array(prof); return o
fixe = lambda Y, X: pente(demi(X, 0), demi(Y, 0)); mel = lambda Y, X: pente(demi(X, 1), demi(Y, 1))

print("\n2. Projets ANSEJ et PME, 11 dates"); R1 = alea(Y, [X]); T = 11; ENT = pente(c(X.mean(0)), c(Y.mean(0))); print(f"   pente : fixes {fixe(Y, X):.3f}, aléatoires {R1['b'][0]:.3f} ({R1['se'][0]:.3f}), dates seules {mel(Y, X):.3f}, entre wilayas {ENT:.3f}")
print(f"   écart-type des visages {R1['sm2']**.5:.3f}, du reste {R1['s2']**.5:.3f} ; f = {R1['f']:.3f} : on retire {100*(1-R1['f']):.0f} % de chaque moyenne ; confiance dans un visage {100*(1-R1['f']**2):.1f} % avec 11 dates, {100*R1['sm2']/(R1['sm2']+R1['s2']):.0f} % avec une seule")
DT = {}
for k in ([0, 10], [0, 5, 10], [0, 2, 5, 8, 10], list(range(11))): q = alea(Y[k], [X[k]]); DT[len(k)] = q["f"], q["b"][0], fixe(Y[k], X[k]), q["se"][0]; print(f"   {len(k):>2} dates : f = {q['f']:.2f}, pente aléatoire {q['b'][0]:+.3f}, pente fixe {DT[len(k)][2]:+.3f}")

print("\n3. Le test : la moyenne des projets de chaque wilaya, ajoutée au modèle"); XB = X.mean(0); M = alea(Y, [X, XB]); w1 = float(M["b"][1] ** 2 / M["V"][1, 1]); print(f"   pente {M['b'][0]:.3f} ; coefficient de la moyenne {M['b'][1]:.3f} ({M['se'][1]:.3f}), t = {M['b'][1]/M['se'][1]:.1f}")
b, Vf = fixe(Y, X), (demi(X, 0) ** 2).sum(); se2 = ((demi(Y, 0) - b * demi(X, 0)) ** 2).sum() / 47 / 10; HA = (b - R1["b"][0]) ** 2 / (se2 / Vf - R1["V"][0, 0]); print(f"   test de Hausman : écart des pentes {R1['b'][0]-b:.3f}, statistique {HA:.0f} (seuil 3,84)")

print("\n4. Ce que les effets fixes ne donnaient pas : les variables permanentes"); U, A = urb / 10, ana / 10; MOD = {"aléatoires": alea(Y, [X, U, A]), "avec moyenne": alea(Y, [X, U, A, XB])}; ECH = {k: alea(Y, z, True, PHI[::4]) for k, z in (("aléatoires", [X, U, A]), ("avec moyenne", [X, U, A, XB]))}
for n, l in (("sans écho", MOD), ("SAR", ECH)):
    for k, q in l.items(): print(f"   {n:<9} {k:<12} rho {q['r']:.2f} ; projets {q['b'][0]:.2f} ({q['se'][0]:.2f}), urbanisation {q['b'][1]:.2f} ({q['se'][1]:.2f}), analphabétisme {q['b'][2]:.2f} ({q['se'][2]:.2f})" + (f", moyenne {q['b'][3]:.2f} ({q['se'][3]:.2f})" if len(q["b"]) > 3 else ""))
q = MOD["avec moyenne"]; VIS = Y.mean(0) - Y.mean() - q["b"][0] * c(XB); EXP = c(U) * q["b"][1] + c(A) * q["b"][2] + c(XB) * q["b"][3]; RES = (1 - q["f"] ** 2) * (VIS - EXP); o = np.argsort(RES); PART = 100 * (1 - ((VIS - EXP) ** 2).sum() / (VIS ** 2).sum()); print(f"   part des visages expliquée par les trois variables : {PART:.0f} % ; Moran du visage {moran(VIS):.2f}, de la part non expliquée {moran(RES):.2f}")
print("   non expliqué, le plus haut : " + ", ".join(f"{nom[i]} {RES[i]:+.2f}" for i in o[::-1][:4]) + " ; le plus bas : " + ", ".join(f"{nom[i]} {RES[i]:+.2f}" for i in o[:4]))

print("\n5. Copies distribuées au hasard, ou non ? Vraie pente 0,50, vrais projets, visages et reste inventés (écarts-types 0,3 et 0,3)"); z = c(XB) / XB.std(); K = 1000; FS = PHI[::12]; SIM = {}
for r in (0, .2, .5):
    q = []
    for _ in range(K):
        m = .3 * (r * z + math.sqrt(1 - r * r) * h.normal(size=N)); y = .5 * X + m + .3 * h.normal(size=X.shape); a = alea(y, [X], F=FS); g = alea(y, [X, XB], F=FS); q.append((fixe(y, X), a["b"][0], g["b"][1] ** 2 / g["V"][1, 1] > 3.8415, a["f"]))
    q = np.array(q); SIM[r] = q[:, 0].mean(), q[:, 0].std(), q[:, 1].mean(), q[:, 1].std(), 100 * q[:, 2].mean(), math.sqrt(((q[:, 0] - .5) ** 2).mean()), math.sqrt(((q[:, 1] - .5) ** 2).mean()), q[:, 3].mean(); s = SIM[r]; print(f"   lien {r:.1f} : fixes {s[0]:.3f} (écart-type {s[1]:.3f}) ; aléatoires {s[2]:.3f} ({s[3]:.3f}) ; erreur typique {s[5]:.3f} et {s[6]:.3f} ; test : étoile dans {s[4]:.0f} % ; f moyen {s[7]:.2f}")
