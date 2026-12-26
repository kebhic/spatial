"""ECO3, chapitre 2 : le SLX, les voisins par leurs caractéristiques. NumPy seul.
   Depuis la racine du dépôt :  python volumes/ECO3/code/02.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=3, suppress=True)
T5 = 2.0167                                                 # seuil de Student à 5 %, 43 degrés de liberté
def mco(Z, y):
    """Pentes, matrice de covariance HC3, covariance ordinaire, résidus."""
    A = np.linalg.inv(Z.T @ Z); b = A @ Z.T @ y; e = y - Z @ b; h = np.einsum("ij,jk,ik->i", Z, A, Z); return b, A @ (Z.T * (e / (1 - h)) ** 2) @ Z @ A, e @ e / (len(y) - Z.shape[1]) * A, e

print("1. Quatre villages sur une route : y = 5 + 2 x + 3 Wx, sans erreur (exemple inventé)"); R4 = np.array([[0, 1, 0, 0], [.5, 0, .5, 0], [0, .5, 0, .5], [0, 0, 1, 0]]); x4 = np.array([1., 2, 4, 3]); y4 = 5 + 2 * x4 + 3 * R4 @ x4; Z4 = np.column_stack([np.ones(4), x4, R4 @ x4])
print(f"Wx = {R4 @ x4} ; y = {y4} ; pentes retrouvées {mco(Z4, y4)[0]} ; x augmente de 1 en B : {3 * R4[:, 1] + 2 * np.eye(4)[1]} ; envoyé par chacun {3 * R4.sum(0)}")

D, N = "donnees/", 48; lire = lambda f: list(csv.DictReader(open(D + f, encoding="utf8"))); T = lire("algerie/wilayas_2008.csv"); code, nom = [r["code"] for r in T], [r["wilaya"] for r in T]; pop, urb, ana = (np.array([float(r[k]) for r in T]) for k in ("population", "urbanisation", "analphabetisme")); C, VOL, ROU = np.zeros((N, N)), np.full((N, N), np.inf), np.full((N, N), np.inf)
for r in lire("algerie/contiguite_48.csv"): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
for r in lire("algerie/routes_48.csv"): i, j = code.index(r["code_i"]), code.index(r["code_j"]); VOL[i, j] = VOL[j, i] = float(r["km_vol"]); ROU[i, j] = ROU[j, i] = float(r["km_route"])
norme = lambda B: B / B.sum(1, keepdims=True); W = norme(C); y = np.log(1000 * np.array([float(r["emploi"]) for r in lire("pme/industrie_2014.csv")]) / pop); X = np.column_stack([np.ones(N), urb / 10, ana / 10])
def ppv(M, k): B = np.zeros((N, N)); B[np.arange(N)[:, None], np.argsort(M, 1)[:, :k]] = 1; return norme(B)
def slx(W, y=y): Z = np.column_stack([X, W @ X[:, 1:]]); return Z, *mco(Z, y)
pc = lambda v: 100 * (1 - math.exp(v / 10))

print("\n2. Emploi industriel (logarithme), SLX, voisines par frontière"); Z, b, V, V0, e = slx(W); S, S0 = np.sqrt(np.diag(V)), np.sqrt(np.diag(V0)); G = {"urbanisation": (1, 3), "analphabétisme": (2, 4)}; EFF = {}
for v, (i, j) in G.items():
    s = math.sqrt(V[i, i] + V[j, j] + 2 * V[i, j]); EFF[v] = (b[i], S[i], b[j], S[j], b[i] + b[j], s); print(f"{v:<15} direct {b[i]:.2f} ({S[i]:.2f})   indirect {b[j]:.2f} ({S[j]:.2f})   total {b[i] + b[j]:.2f} ({s:.2f})   corrélation des deux {V[i, j] / S[i] / S[j]:.2f}   intervalle du total {b[i] + b[j] - T5 * s:.2f} à {b[i] + b[j] + T5 * s:.2f}")
R2 = 1 - e @ e / ((y - y.mean()) ** 2).sum(); r_x = {v: np.corrcoef(X[:, i], Z[:, j])[0, 1] for v, (i, j) in G.items()}; print("écarts-types ordinaires", S0[1:], "; R2 =", round(R2, 2), "; corrélation de x et Wx :", {k: round(float(q), 2) for k, q in r_x.items()})
h = np.random.default_rng(32); PERM = [h.permutation(N) for _ in range(9999)]; mor = lambda e: (float(e @ W @ e / (e @ e)), (1 + sum(e[p] @ W @ e[p] >= e @ W @ e for p in PERM)) / 10000); MOR = mor(e); print(f"Moran des résidus {MOR[0]:.3f}, p = {MOR[1]:.3f}")

print("\n3. Ce que chaque wilaya envoie : somme de sa colonne de W"); CO = W.sum(0); o = np.argsort(-CO); print("moyenne", round(CO.mean(), 3), "; plus fortes", [(nom[i], round(float(CO[i]), 2)) for i in o[:4]], "; plus faibles", [(nom[i], round(float(CO[i]), 2)) for i in o[-3:]])

print("\n4. Quel voisinage ? Onze définitions"); VOIS = {"frontière": W, "3 plus proches": ppv(VOL, 3), "5 plus proches": ppv(VOL, 5), "8 plus proches": ppv(VOL, 8), "5 plus proches, route": ppv(ROU, 5)} | {f"distance^-{g}": norme(VOL ** -float(g)) for g in (1, 2, 3)} | {f"route^-{g}": norme(ROU ** -float(g)) for g in (1, 2, 3)}; COMP = {}
rss0 = (mco(X, y)[3] ** 2).sum()
for k, w in VOIS.items():
    Q, b_, V_, _, e_ = slx(w); s = math.sqrt(V_[2, 2] + V_[4, 4] + 2 * V_[2, 4]); F = (rss0 - e_ @ e_) / 2 / (e_ @ e_ / 43); COMP[k] = (N * math.log(e_ @ e_ / N) + N * (math.log(2 * math.pi) + 1) + 12, b_[2], b_[4], b_[2] + b_[4], s, F, np.corrcoef(X[:, 2], Q[:, 4])[0, 1]); print(f"{k:<22} AIC {COMP[k][0]:>5.1f}   direct {b_[2]:.2f}   indirect {b_[4]:.2f}   total {b_[2] + b_[4]:.2f} ({s:.2f})   soit {pc(b_[2] + b_[4]):.1f} %   F = {F:.2f}   corr(x, Wx) {COMP[k][6]:.2f}")
P = np.linspace(.1, 8, 80); PROF = [(lambda e: float(N * np.log(e @ e / N)))(slx(norme(VOL ** -g))[4]) for g in P]; k = int(np.argmin(PROF)); IC = P[np.array(PROF) - min(PROF) < 3.841]; print(f"puissance de la distance la mieux ajustée : {P[k]:.1f} ; valeurs compatibles à 95 % : de {IC.min():.1f} à {IC.max():.1f}")
print("ce qui se passe quand la distance compte de moins en moins :"); BORD = {}
for g in (3, 2, 1, .5, .1): Q, b_, V_, _, e_ = slx(norme(VOL ** -float(g))); BORD[g] = (np.corrcoef(X[:, 2], Q[:, 4])[0, 1], Q[:, 4].std(), b_[2], b_[4], math.sqrt(V_[4, 4]), b_[2] + b_[4], math.sqrt(V_[2, 2] + V_[4, 4] + 2 * V_[2, 4])); print(f"   puissance {g:<4} écart-type de Wx {BORD[g][1]:.3f}   direct {b_[2]:.2f}   indirect {b_[4]:.2f} ({BORD[g][4]:.2f})   total {BORD[g][5]:.2f} ({BORD[g][6]:.2f})")

print("\n5. Les résidus gardent une trace de la carte"); I = np.eye(N); M = I - Z @ np.linalg.inv(Z.T @ Z) @ Z.T; A = M @ W; q = N - 5; m = np.trace(A) / q; v = (np.trace(A @ M @ W.T) + np.trace(A @ A) + np.trace(A) ** 2) / (q * (q + 2)) - m * m; ZM = (MOR[0] - m) / math.sqrt(v); print(f"Moran {MOR[0]:.3f}, attendu {m:.3f}, z = {ZM:.2f}")
K = np.clip(1 - np.where(np.isinf(VOL), 0, VOL) / 300, 0, None); B = np.linalg.inv(Z.T @ Z); VC = B @ Z.T @ (np.outer(e, e) * K) @ Z @ B; CON = [math.sqrt(VC[2, 2]), math.sqrt(VC[4, 4]), math.sqrt(VC[2, 2] + VC[4, 4] + 2 * VC[2, 4])]; print(f"analphabétisme, écarts-types de Conley (300 km) : direct {CON[0]:.2f}, indirect {CON[1]:.2f}, total {CON[2]:.2f}")
om = np.linalg.eigvals(W).real
def durbin_erreurs(l): A = I - l * W; b, _, V0, e = mco(A @ Z, A @ y); return N * np.log(e @ e / N) - 2 * np.log(1 - l * om).sum(), b, V0
l = min(np.linspace(-.9, .95, 371), key=lambda l: durbin_erreurs(l)[0]); _, bd, Vd = durbin_erreurs(l); SDEM = (l, bd[2], bd[4], bd[2] + bd[4], math.sqrt((Vd[2, 2] + Vd[4, 4] + 2 * Vd[2, 4]) * 43 / 48)); print(f"SDEM : lambda {l:.2f}, direct {bd[2]:.2f}, indirect {bd[4]:.2f}, total {SDEM[3]:.2f} ({SDEM[4]:.2f})")

print("\n6. Chercher son voisinage : 20 000 cartes simulées"); S_ = 20000; LQ = [np.linalg.qr(np.column_stack([X, w @ X[:, 1:]]))[0] for w in VOIS.values()]; Q0 = np.linalg.qr(X)[0]; b0, _, _, e0 = mco(X, y); f = lambda Q, Y: (Y * Y).sum(0) - ((Q.T @ Y) ** 2).sum(0)
Y = (X @ b0)[:, None] + math.sqrt(e0 @ e0 / 45) * h.normal(size=(N, S_)); r0 = f(Q0, Y); FF = np.array([(r0 - f(Q, Y)) / 2 / (f(Q, Y) / 43) for Q in LQ]); s5 = 3.2145; Fobs = max(c[5] for c in COMP.values()); PMAX = (1 + (FF.max(0) >= Fobs).sum()) / (S_ + 1)
FAUX = (100 * (FF[0] > s5).mean(), 100 * (FF.max(0) > s5).mean(), np.quantile(FF.max(0), .95), PMAX); print(f"sans aucun effet des voisines : frontière seule {FAUX[0]:.1f} % de faux résultats ; la meilleure des 11 : {FAUX[1]:.1f} % ; seuil corrigé {FAUX[2]:.2f} au lieu de {s5:.2f} ; F observé {Fobs:.2f}, p corrigée {PMAX:.4f}")
Y = (Z @ b)[:, None] + math.sqrt(e @ e / 43) * h.normal(size=(N, S_)); vrai = b[2] + b[4]; TOT, SE, RS = [], [], []
for w in VOIS.values(): Q = np.column_stack([X, w @ X[:, 1:]]); A = np.linalg.inv(Q.T @ Q); c = A @ Q.T @ Y; r = ((Y - Q @ c) ** 2).sum(0); u = np.array([0, 0, 1, 0, 1]); TOT.append(u @ c); SE.append(np.sqrt(r / 43 * (u @ A @ u))); RS.append(r)
TOT, SE, RS = map(np.array, (TOT, SE, RS)); k = RS.argmin(0), np.arange(S_); couv = lambda t, s: 100 * (abs(t - vrai) < T5 * s).mean(); CHOIX = (100 * (k[0] == 0).mean(), couv(TOT[0], SE[0]), couv(TOT[k], SE[k]), 100 * np.isin(k[0], [5, 8]).mean()); print(f"vrai voisinage : la frontière. Le meilleur ajustement la désigne dans {CHOIX[0]:.0f} % des cas ; l'intervalle du total contient la vérité : {CHOIX[1]:.1f} % avec la frontière, {CHOIX[2]:.1f} % avec le voisinage choisi")
