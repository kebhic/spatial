"""ECO3, chapitre 3 : le SAR, les voisins par leur résultat. NumPy seul.
   Depuis la racine du dépôt :  python volumes/ECO3/code/03.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=3, suppress=True)

print("1. Quatre villages autour d'un lac, rho = 0,5 et beta = 6 (exemple inventé)"); R4 = np.array([[0, .5, 0, .5], [.5, 0, .5, 0], [0, .5, 0, .5], [.5, 0, .5, 0]]); V4 = np.linalg.inv(np.eye(4) - .5 * R4); v = np.array([6., 0, 0, 0]); som = np.zeros(4)
for k in range(5): som += v; print(f"vague {k} : {v}   cumul {som}"); v = .5 * R4 @ v
print(f"à la fin : {6 * V4[:, 0]} ; direct {6 * np.trace(V4) / 4:.0f}, indirect {6 * (V4.sum() - np.trace(V4)) / 4:.0f}, total {6 * V4.sum() / 4:.0f}")

D, N = "donnees/", 48; lire = lambda f: list(csv.DictReader(open(D + f, encoding="utf8"))); T = lire("algerie/wilayas_2008.csv"); code, nom = [r["code"] for r in T], [r["wilaya"] for r in T]; pop, urb, ana = (np.array([float(r[k]) for r in T]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for r in lire("algerie/contiguite_48.csv"): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); I = np.eye(N); om = np.linalg.eigvals(W).real; y = np.log(1000 * np.array([float(r["emploi"]) for r in lire("pme/industrie_2014.csv")]) / pop); X = np.column_stack([np.ones(N), urb / 10, ana / 10]); WX = np.column_stack([X, W @ X[:, 1:]]); NOMS = {"urbanisation": 1, "analphabétisme": 2}
GR = np.linspace(-.95, .98, 387); LD = np.log(1 - np.outer(GR, om)).sum(1)
def sar(Y, Z):
    """Maximum de vraisemblance, une colonne de Y par échantillon : rho, coefficients, variance."""
    Y = Y.reshape(N, -1); P = np.linalg.pinv(Z); U, V = Y - Z @ (P @ Y), W @ Y; V = V - Z @ (P @ V); s = (U * U).sum(0) - 2 * np.outer(GR, (U * V).sum(0)) + np.outer(GR ** 2, (V * V).sum(0)); L = LD[:, None] - N / 2 * np.log(s); k = np.clip(L.argmax(0), 1, len(GR) - 2); j = np.arange(Y.shape[1]); a, b, c = L[k - 1, j], L[k, j], L[k + 1, j]; r = GR[k] + .5 * (GR[1] - GR[0]) * (a - c) / (a - 2 * b + c); B = P @ (Y - r * (W @ Y)); return r, B, ((Y - r * (W @ Y) - Z @ B) ** 2).mean(0)
def covariance(r, b, s2, Z):
    """Inverse de l'information de Fisher, ordre : coefficients, rho (la variance est éliminée)."""
    G = W @ np.linalg.inv(I - r * W); m = G @ Z @ b; q = Z.shape[1]; J = np.zeros((q + 2, q + 2)); J[:q, :q] = Z.T @ Z / s2; J[:q, q] = J[q, :q] = Z.T @ m / s2; J[q, q] = np.trace(G @ G + G.T @ G) + m @ m / s2; J[q, q + 1] = J[q + 1, q] = np.trace(G) / s2; J[q + 1, q + 1] = N / 2 / s2 ** 2; return np.linalg.inv(J)[:q + 1, :q + 1]
trV = lambda r: (1 / (1 - np.multiply.outer(r, om))).sum(-1) / N                # moyenne de la diagonale de V
r, B, s2 = sar(y, X); rho, b, s2 = float(r[0]), B[:, 0], float(s2[0]); K = covariance(rho, b, s2, X); S = np.sqrt(np.diag(K)); print(f"\n2. SAR, emploi industriel : rho = {rho:.2f} ({S[3]:.2f}) ; urbanisation {b[1]:.2f} ({S[1]:.2f}) ; analphabétisme {b[2]:.2f} ({S[2]:.2f})")
h = np.random.default_rng(33); t = h.multivariate_normal(np.r_[b, rho], K, 100000); t = t[abs(t[:, 3]) < 1]; EFF = {}
for v, i in NOMS.items():
    d, T_ = b[i] * trV(rho), b[i] / (1 - rho); g = np.zeros(4); g[i], g[3] = 1 / (1 - rho), b[i] / (1 - rho) ** 2; se = math.sqrt(g @ K @ g); Dt, Tt = t[:, i] * trV(t[:, 3]), t[:, i] / (1 - t[:, 3]); Q = lambda z: tuple(np.quantile(z, [.025, .975])); EFF[v] = dict(direct=d, indirect=T_ - d, total=T_, se=se, idir=Q(Dt), iind=Q(Tt - Dt), itot=Q(Tt)); print(f"{v:<15} direct {d:.2f} [{Q(Dt)[0]:.2f} ; {Q(Dt)[1]:.2f}]   indirect {T_ - d:.2f} [{Q(Tt - Dt)[0]:.2f} ; {Q(Tt - Dt)[1]:.2f}]   total {T_:.2f} [{Q(Tt)[0]:.2f} ; {Q(Tt)[1]:.2f}]   écart-type du total (delta) {se:.2f}")
V = np.linalg.inv(I - rho * W); RAP = 1 / ((1 - rho) * trV(rho)) - 1; print(f"moyenne de la diagonale de V : {trV(rho):.3f} ; rapport indirect / direct : {RAP:.2f} pour toutes les variables ; diagonale de {np.diag(V).min():.3f} ({nom[np.diag(V).argmin()]}) à {np.diag(V).max():.3f} ({nom[np.diag(V).argmax()]})")
e = (I - rho * W) @ y - X @ b; PERM = [h.permutation(N) for _ in range(9999)]; mor = e @ W @ e / (e @ e); PM = (1 + sum(e[p] @ W @ e[p] / (e @ e) >= mor for p in PERM)) / 10000; print(f"Moran des résidus : {mor:.3f}, p = {PM:.2f}")

print("\n3. Jusqu'où va l'effet ? Part de l'effet total par cercle"); O = np.full((N, N), 99); np.fill_diagonal(O, 0); A = I.copy()
for k in range(1, 12): A = (A @ (C + I) > 0) * 1.; O[(A > 0) & (O == 99)] = k
CER = [100 * V[O == k].sum() / V.sum() for k in range(3)] + [100 * V[O >= 3].sum() / V.sum()]; bx = np.linalg.lstsq(WX, y, rcond=None)[0]; tx = bx[2] + bx[4]; CSLX = [100 * bx[2] / tx, 100 * bx[4] / tx, 0, 0]
print("SAR :", [round(float(q)) for q in CER], "%   SLX, analphabétisme :", [round(float(q)) for q in CSLX], "% ; ordre maximal", O.max())
W2 = (O == 2) * 1.; W2 /= W2.sum(1, keepdims=True); Z = np.column_stack([WX, W2 @ X[:, 1:]]); A = np.linalg.inv(Z.T @ Z); c = A @ Z.T @ y; u = y - Z @ c; H = np.einsum("ij,jk,ik->i", Z, A, Z); sc = np.sqrt(np.diag(A @ (Z.T * (u / (1 - H)) ** 2) @ Z @ A)); att = A @ Z.T @ (V @ X @ b); DEUX = (c[6], sc[6], att[6]); print(f"effet du second cercle, analphabétisme : estimé {c[6]:.2f} ({sc[6]:.2f}) ; attendu si le SAR est vrai {att[6]:.2f} ; attendu si le SLX est vrai 0")

print("\n4. La même proportion pour tout le monde"); r_, B_, _ = sar(y, WX); rd, bd = float(r_[0]), B_[:, 0]; tv = trV(rd); tw = float(np.trace(np.linalg.inv(I - rd * W) @ W)) / N; SDM = {}
for v, i in NOMS.items(): d = bd[i] * tv + bd[i + 2] * tw; T_ = (bd[i] + bd[i + 2]) / (1 - rd); SDM[v] = (d, T_ - d, T_); print(f"{v:<15} rapport indirect / direct : SAR {EFF[v]['indirect'] / EFF[v]['direct']:.2f} ; SLX {bx[i + 2] / bx[i]:.2f} ; SDM {SDM[v][1] / d:.2f}   (total SDM {T_:.2f})")

print("\n5. Un monde où une seule variable déborde : 10 000 cartes, y = -0,7 anal - 0,7 W anal - 0,3 urb + erreur"); S_ = 10000; vrai = X @ [0, -.3, -.7] + W @ X @ [0, 0, -.7]; Y = vrai[:, None] + .45 * h.normal(size=(N, S_)); r, B, _ = sar(Y, X); tr = trV(r); r2, B2, _ = sar(Y, WX); MONDE = {}
q2 = (om / (1 - np.multiply.outer(r2, om))).sum(1) / N; tr2 = trV(r2); Z = np.linalg.pinv(WX) @ Y
for v, i, dv, iv in (("urbanisation", 1, -.3, 0), ("analphabétisme", 2, -.7, -.7)): d = B[i] * tr; a = B[i] / (1 - r) - d; d2 = B2[i] * tr2 + B2[i + 2] * q2; a2 = (B2[i] + B2[i + 2]) / (1 - r2) - d2; MONDE[v] = (dv, iv, d.mean(), a.mean(), Z[i].mean(), Z[i + 2].mean(), np.median(d2), np.median(a2)); print(f"{v:<15} vrai direct {dv}, vrai indirect {iv} ; SAR : {d.mean():.2f} et {a.mean():.2f} ; SLX : {Z[i].mean():.2f} et {Z[i + 2].mean():.2f} ; SDM (médiane) : {np.median(d2):.2f} et {np.median(a2):.2f}")
print(f"rho moyen trouvé {r.mean():.2f}, alors qu'il n'y a aucune influence du résultat")

print("\n6. Les marges d'erreur sont-elles justes avec 48 wilayas ? 2 000 cartes où le SAR est vrai"); Y = V @ ((X @ b)[:, None] + math.sqrt(s2) * h.normal(size=(N, 2000))); r, B, v2 = sar(Y, X); ok = np.zeros(2); vt = b[2] / (1 - rho)
for k in range(2000):
    Kk = covariance(r[k], B[:, k], v2[k], X); a = B[2, k] / (1 - r[k]); g = np.array([0, 0, 1 / (1 - r[k]), B[2, k] / (1 - r[k]) ** 2]); s = math.sqrt(g @ Kk @ g); z = h.multivariate_normal(np.r_[B[:, k], r[k]], Kk, 2000); z = z[abs(z[:, 3]) < 1]; q = np.quantile(z[:, 2] / (1 - z[:, 3]), [.025, .975]); ok += abs(a - vt) < 1.96 * s, q[0] < vt < q[1]
COUV = 100 * ok / 2000; print(f"rho moyen {r.mean():.2f} au lieu de {rho:.2f} ; l'intervalle à 95 % du total contient la vérité : delta {COUV[0]:.0f} %, tirages {COUV[1]:.0f} %")
print(f"corrélation entre le coefficient de l'analphabétisme et rho : {K[2, 3] / S[2] / S[3]:.2f}")
