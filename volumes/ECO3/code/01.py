"""ECO3, chapitre 1 : la famille des modèles et ses emboîtements. NumPy seul.
   Depuis la racine du dépôt :  python volumes/ECO3/code/01.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=3, suppress=True)

print("1. Trois villages : deux écritures pour les mêmes nombres (exemple inventé)"); R3 = np.array([[0, 1, 0], [.5, 0, .5], [0, 1, 0]]); x3, u3 = np.array([0., 2, 4]), np.array([2., 1, 0]); e3 = u3 - .5 * R3 @ u3; y3 = 10 + 4 * x3 + u3
print(f"chocs {e3} ; y par les erreurs : {y3} ; y par le Durbin contraint : {.5 * R3 @ y3 + 5 + 4 * x3 - 2 * R3 @ x3 + e3}")

D, N = "donnees/", 48; lire = lambda f: list(csv.DictReader(open(D + f, encoding="utf8"))); T = lire("algerie/wilayas_2008.csv"); code, nom = [r["code"] for r in T], [r["wilaya"] for r in T]; pop, urb, ana = (np.array([float(r[k]) for r in T]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for r in lire("algerie/contiguite_48.csv"): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); om = np.linalg.eigvals(W).real; emploi = np.array([float(r["emploi"]) for r in lire("pme/industrie_2014.csv")]); ind = 1000 * emploi / pop; y = np.log(ind)
X = np.column_stack([np.ones(N), urb / 10, ana / 10]); WX = np.column_stack([X, W @ X[:, 1:]]); I = np.eye(N)
# nom : (rho, theta, lambda présents ?)
FAM = {"linéaire": (0, 0, 0), "SLX": (0, 1, 0), "SAR": (1, 0, 0), "SEM": (0, 0, 1), "SDM": (1, 1, 0), "SDEM": (0, 1, 1), "SAC": (1, 0, 1), "GNS": (1, 1, 1)}
FLECHES = [("SLX", "linéaire"), ("SAR", "linéaire"), ("SEM", "linéaire"), ("SDM", "SLX"), ("SDM", "SAR"), ("SDM", "SEM"), ("SDEM", "SLX"), ("SDEM", "SEM"), ("SAC", "SAR"), ("SAC", "SEM"), ("GNS", "SDM"), ("GNS", "SDEM"), ("GNS", "SAC")]
ld = lambda r: np.log(1 - np.outer(np.atleast_1d(r), om)).sum(1)                  # ln det(I - rW)
def vraisemblance(m, Y, gr, gl):
    """Log-vraisemblance maximale de chaque colonne de Y, avec rho et lambda, sur les grilles gr et gl."""
    r_, t_, l_ = FAM[m]; Z0 = WX if t_ else X; gr = gr if r_ else np.zeros(1); gl = gl if l_ else np.zeros(1); M = np.full(Y.shape[1], -np.inf); br, bl = np.zeros(Y.shape[1]), np.zeros(Y.shape[1]); Lr, Ll = ld(gr), ld(gl)
    for l, d in zip(gl, Ll):
        A = I - l * W; Q = np.linalg.qr(A @ Z0)[0]; U, V = A @ Y, A @ W @ Y; U, V = U - Q @ (Q.T @ U), V - Q @ (Q.T @ V)
        s = (U * U).sum(0) - 2 * np.outer(gr, (U * V).sum(0)) + np.outer(gr ** 2, (V * V).sum(0)); L = -N / 2 * (np.log(2 * math.pi * s / N) + 1) + Lr[:, None] + d; k = L.argmax(0); v = L[k, np.arange(L.shape[1])]; b = v > M; M[b], br[b], bl[b] = v[b], gr[k[b]], l
    return M, br, bl
def estimer(m):
    r = l = 0.; p = 1.; gr = gl = np.linspace(-.96, .98, 98)
    for _ in range(4): L, r, l = (float(q[0]) for q in vraisemblance(m, y[:, None], gr, gl)); p = (gr[1] - gr[0]); gr, gl = (np.linspace(max(v - p, -.99), min(v + p, .99), 21) for v in (r, l))
    Z = WX if FAM[m][1] else X; A = I - l * W; b = np.linalg.lstsq(A @ Z, A @ (y - r * W @ y), rcond=None)[0]; e = A @ (y - r * W @ y - Z @ b); k = Z.shape[1] + 1 + FAM[m][0] + FAM[m][2]; th = b[3:] if FAM[m][1] else np.zeros(2)
    return dict(L=L, rho=r, lam=l, b=b, theta=th, k=k, aic=2 * k - 2 * L, s=math.sqrt(e @ e / N), total=(b[1:3] + th) / (1 - r))
c = y - y.mean(); print(f"\n2. Emploi industriel pour 1 000 habitants, 2014 : de {ind.min():.1f} ({nom[ind.argmin()]}) à {ind.max():.1f} ({nom[ind.argmax()]}) ; pays {1000 * emploi.sum() / pop.sum():.1f} ; Moran du logarithme {c @ W @ c / (c @ c):.2f}")
print(f"{'':<10}{'log-vrais.':>11}{'coef.':>6}{'AIC':>7}{'rho':>7}{'lambda':>8}{'b urb.':>8}{'b anal.':>8}{'th urb.':>9}{'th anal.':>9}{'total urb.':>11}{'total anal.':>12}"); E = {m: estimer(m) for m in FAM}
for m, q in E.items(): print(f"{m:<10}{q['L']:>11.2f}{q['k']:>6}{q['aic']:>7.1f}{q['rho']:>7.2f}{q['lam']:>8.2f}{q['b'][1]:>8.2f}{q['b'][2]:>8.2f}{q['theta'][0]:>9.2f}{q['theta'][1]:>9.2f}{q['total'][0]:>11.2f}{q['total'][1]:>12.2f}")

def chi2(x, k): return math.erfc(math.sqrt(x / 2)) if k == 1 else math.exp(-x / 2)      # probabilité de dépasser x, 1 ou 2 degrés
print("\n3. Descendre la famille : rapport de vraisemblance"); LR = {}
for g, p in FLECHES: d = E[g]["k"] - E[p]["k"]; v = 2 * (E[g]["L"] - E[p]["L"]); LR[g, p] = (v, d, chi2(v, d)); print(f"{g:>5} -> {p:<9} LR = {v:>5.2f}, {d} contrainte(s), p = {chi2(v, d):.4f}")

print("\n4. Le test se trompe-t-il 5 fois sur 100 avec 48 wilayas ? 5 000 cartes par modèle simple"); h = np.random.default_rng(31); S = 5000; g1 = np.linspace(-.98, .98, 197); g2 = np.linspace(-.98, .98, 99); TAILLE = {}
for p in ("linéaire", "SLX", "SAR", "SEM", "SDM", "SDEM", "SAC"):
    q = E[p]; Z = WX if FAM[p][1] else X; Y = np.linalg.solve(I - q["rho"] * W, (Z @ q["b"])[:, None] + np.linalg.solve(I - q["lam"] * W, q["s"] * h.normal(size=(N, S)))); f = lambda m: vraisemblance(m, Y, *((g2, g2) if FAM[m][0] and FAM[m][2] else (g1, g1)))[0]; L0 = f(p)
    for g, a in FLECHES:
        if a == p: v = 2 * (f(g) - L0); s = 3.841 if LR[g, a][1] == 1 else 5.991; TAILLE[g, a] = (100 * (v > s).mean(), np.quantile(v, .95), (1 + (v >= LR[g, a][0]).sum()) / (S + 1)); print(f"{g:>5} -> {a:<9} refuse à tort {TAILLE[g, a][0]:>5.1f} % ; seuil exact {TAILLE[g, a][1]:.2f} au lieu de {s:.2f} ; p simulée {TAILLE[g, a][2]:.4f}")
