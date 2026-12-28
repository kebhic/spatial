"""ECO6, chapitre 7 : la maison et le radiateur. Court terme, long terme. NumPy, quelques secondes.
   Depuis la racine du dépôt :  python volumes/ECO6/code/07.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(607); np.set_printoptions(precision=3, suppress=True); inv = np.linalg.inv
def film(W, t, r, e, b=1.):
    """y(t) = tau y(t-1) + rho W y(t) + eta W y(t-1) + beta x. Rend le premier effet, la matrice de passage d'une année à l'autre, et l'effet final."""
    J = np.eye(len(W)); A = inv(J - r * W); return b * A, A @ (t * J + e * W), b * inv((1 - t) * J - (r + e) * W)
def annees(S0, B, H, dure=True):
    S, x, o = S0, S0, [S0]
    for _ in range(H): x = B @ x; S = S + x; o.append(S if dure else x)
    return o

print("1. Trois communes A - B - C, tau = 0,5, eta = 0,25, rho = 0, beta = 3 (exemple inventé)"); W3 = np.array([[0, 1, 0], [.5, 0, .5], [0, 1, 0]]); S0, B3, SF = film(W3, .5, 0, .25, 3); PERM, TEMP = annees(S0, B3, 20), annees(S0, B3, 20, False)
for k in (0, 1, 2, 3, 5, 10): print(f"   année {k:>2} : radiateur allumé pour toujours {PERM[k][:, 0]} ; allumé un an {TEMP[k][:, 0]}")
print(f"   à la fin {SF[:, 0]} ; somme des années du radiateur allumé un an {sum(annees(S0, B3, 200, False))[:, 0]}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10]); XL = np.column_stack([X, W @ X[:, 1:]])
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
I = np.eye(N); om = np.linalg.eigvals(W).real
print("2. Une photo ne dit pas la vitesse : trois films, la même fin (rho* = 0,524)"); RS = .524; VIT = {}
for t in (.3, .6, .9): r, e = 0, RS * (1 - t); a, B, F = film(W, t, r, e, 1 - t); g = (t + e) / (1 - r); q = annees(a, B, 60); VIT[t] = g, math.log(.5) / math.log(g), math.log(.05) / math.log(g), F, q; print(f"   tau {t} : la première année {100*(1-g):.0f} % de l'effet final ; la moitié en {VIT[t][1]:.1f} ans, 95 % en {VIT[t][2]:.0f} ans ; écart avec le SAR à la fin {abs(F - inv(I - RS * W)).max():.0e}")

R0 = lire("pme/pme_48.csv"); AN = range(2003, 2023); P = np.array([par_code([q for q in R0 if q["periode"] == f"{a}-12"], "pme") for a in AN]); L = np.log(1000 * P / pop); GR = np.linspace(-.9, .95, 1851); LD = np.log(1 - np.outer(GR, om)).sum(1)
def net(z): return z - z.mean(0) - z.mean(1, keepdims=True) + z.mean()                                    # on retire la moyenne de chaque wilaya et de chaque année
class Panel:
    """Maximum de vraisemblance avec effets de wilaya et d'année. b = (tau, eta)."""
    def __init__(s, L):
        y, x = L[1:], L[:-1]; s.T = len(y); s.y, s.wy = net(y).ravel(), net(y @ W.T).ravel(); s.Z = np.column_stack([net(x).ravel(), net(x @ W.T).ravel()]); s.Q = inv(s.Z.T @ s.Z); p = s.Q @ s.Z.T; s.b0, s.b1 = p @ s.y, p @ s.wy; u, v = s.y - s.Z @ s.b0, s.wy - s.Z @ s.b1; s.S = u @ u - 2 * GR * (u @ v) + GR ** 2 * (v @ v); s.M = N * s.T / 2; s.L = s.T * LD - s.M * np.log(s.S); k = int(s.L.argmax()); s.r = GR[k]; s.b = s.b0 - s.r * s.b1; s.s2 = s.S[k] / 2 / s.M; s.se = np.sqrt(np.diag(s.Q) * s.s2); s.LR0 = 2 * (s.L[k] - s.L[np.abs(GR).argmin()]); s.som = s.r + s.b.sum()
    def LR(s, som): f = s.b0.sum() - GR * s.b1.sum() + GR - som; return 2 * (s.L.max() - (s.T * LD - s.M * np.log(s.S + f ** 2 / s.Q.sum())).max())
    def bornes(s): g = np.linspace(s.som - .2, s.som + .15, 3501); ok = [q for q in g if s.LR(q) < 3.8415]; return ok[0], ok[-1]
print("\n3. Les PME, 48 wilayas, fin 2003 à fin 2022"); PER = {}
for n, l in (("2003-2022", L), ("2003-2012", L[:10]), ("2012-2022", L[9:])):
    M = Panel(l); a, c = M.bornes(); PER[n] = M, a, c; f = lambda z: f"{1/(1-z):.0f}" if z < 1 else "sans fin"; print(f"   {n} : tau {M.b[0]:.3f} ({M.se[0]:.3f}), rho {M.r:.3f} (LR {M.LR0:.1f}), eta {M.b[1]:.3f} ({M.se[1]:.3f}) ; somme {M.som:.3f}, de {a:.3f} à {c:.3f} ; court terme {1/(1-M.r):.2f}, long terme {1/(1-M.som):.1f}, de {f(a)} à {f(c)}")
M = PER["2003-2022"][0]; t, e = M.b; r = M.r; a, B, F = film(W, t, r, e); g = (t + e) / (1 - r); q = annees(a, B, 40); PME = dict(t=t, r=r, e=e, g=g, F=F, q=q); j = nom.index("Setif"); vois = C[j] > 0
print(f"   vitesse g = {g:.3f} : la moitié en {math.log(.5)/math.log(g):.1f} ans, 95 % en {math.log(.05)/math.log(g):.0f} ans")
print("   1 % de PME en plus chaque année à Sétif : " + " ; ".join(f"année {k} : chez elle {q[k][j, j]:.2f} %, une voisine {q[k][vois, j].mean():.3f} %" for k in (0, 5, 10, 20)) + f" ; à la fin {F[j, j]:.1f} % et {F[vois, j].mean():.3f} %"); print(f"   écho caché dans le long terme : rho* = (rho + eta)/(1 - tau) = {(r+e)/(1-t):.2f}")

print("\n4. Le biais des petits T : on simule avec des valeurs connues, puis on corrige"); R = 400
def monde(t, r, e, R=R, T=19):
    """Panneaux simulés à partir de fin 2003, avec les effets de wilaya et d'année que les données donnent pour ces valeurs."""
    u = L[1:] - r * L[1:] @ W.T - t * L[:-1] - e * L[:-1] @ W.T; c = u.mean(0) + u.mean(1, keepdims=True) - u.mean(); s_ = math.sqrt(((u - c) ** 2).sum() / 47 / 18); A = inv(I - r * W); o = []
    for _ in range(R):
        y = [L[0]]
        for k in range(T): y.append(A @ (t * y[-1] + e * W @ y[-1] + c[k] + s_ * h.normal(size=N)))
        o.append(Panel(np.array(y)))
    return o
def moyenne(o): return np.array([np.mean([m.b[0] for m in o]), np.mean([m.r for m in o]), np.mean([m.b[1] for m in o])])
obs = np.array([t, r, e]); BIA = monde(t, r, e); mb = moyenne(BIA); print(f"   vrai tau {t:.3f}, trouvé {mb[0]:.3f} en moyenne ; vrai rho {r:.3f}, trouvé {mb[1]:.3f} ; vrai eta {e:.3f}, trouvé {mb[2]:.3f}"); th = obs.copy()
for _ in range(6): th = th + obs - moyenne(monde(*th, R=300))
COR = th; print(f"   corrigé : tau {th[0]:.3f}, rho {th[1]:.3f}, eta {th[2]:.3f} ; somme {th.sum():.3f} ; long terme {1/(1-th.sum()):.0f} ; la moitié en {math.log(.5)/math.log((th[0]+th[2])/(1-th[1])):.0f} ans"); LT = np.array([1 / (1 - m.som) for m in BIA]); print(f"   long terme vrai {1/(1-obs.sum()):.1f} ; trouvé, au milieu des essais {np.median(LT):.1f}, 95 % entre {np.quantile(LT, .025):.1f} et {np.quantile(LT, .975):.1f}")
