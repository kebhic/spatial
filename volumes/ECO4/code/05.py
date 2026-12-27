"""ECO4, chapitre 5 : instruments et doubles moindres carrés dans un SAR. NumPy et SciPy (lois de Fisher), environ une minute.
   Depuis la racine du dépôt :  python volumes/ECO4/code/05.py"""
import csv, math
import numpy as np
from scipy.stats import f as Fisher, chi2

class SAR:
    """X contient la constante. H : instruments en plus de X. Y : une carte par colonne."""
    def __init__(s, W, X, H=None):
        s.W, s.X, s.n, s.k = W, X, len(W), X.shape[1]; s.I = np.eye(s.n); s.Q = np.linalg.qr(X)[0]; s.M = s.I - s.Q @ s.Q.T; s.om = np.linalg.eigvals(W).real; s.G = np.linspace(max(-.999, 1 / s.om.min() + .001), .999, 1200); s.ld = np.log(1 - s.G[:, None] * s.om).sum(1); s.pose(np.column_stack([W @ X[:, 1:], W @ W @ X[:, 1:]]) if H is None else H)
    def pose(s, H): U, d, _ = np.linalg.svd(s.M @ H, full_matrices=False); s.K = U[:, d > 1e-9 * d[0]]; s.q = s.K.shape[1]; return s
    def ml(s, Y):
        a, b = s.M @ Y, s.M @ (s.W @ Y); r = s.G[:, None]; L = s.ld[:, None] - s.n / 2 * np.log((a * a).sum(0) - 2 * r * (a * b).sum(0) + r * r * (b * b).sum(0)); i = np.clip(L.argmax(0), 1, len(s.G) - 2); c = np.arange(L.shape[1]); u, v, w = L[i - 1, c], L[i, c], L[i + 1, c]; return s.G[i] + (s.G[1] - s.G[0]) * (u - w) / (2 * (u - 2 * v + w))
    def info(s, r, b, s2): A = s.W @ np.linalg.inv(s.I - r * s.W); m = s.M @ A @ s.X @ b; return m @ m / s2, np.sum(A * A.T) + np.sum(A * A) - 2 * np.trace(A) ** 2 / s.n, m
    def dmc(s, Y):
        """Doubles moindres carrés : rho, écart-type, F de la première étape, Sargan, F d'Anderson-Rubin en fonction de rho."""
        a, b = s.M @ Y, s.M @ (s.W @ Y); pa, pb = s.K.T @ a, s.K.T @ b; r = (pa * pb).sum(0) / (pb ** 2).sum(0); e = a - r * b; s2 = (e ** 2).sum(0) / (s.n - s.k - 1); dl = s.n - s.k - s.q; F = ((pb ** 2).sum(0) / s.q) / (((b ** 2).sum(0) - (pb ** 2).sum(0)) / dl); J = ((pa - r * pb) ** 2).sum(0) / ((e ** 2).sum(0) / s.n)
        def ar(r0): z, e = pa - r0 * pb, a - r0 * b; h = (z ** 2).sum(0); return h / s.q / (((e ** 2).sum(0) - h) / dl)
        return r, np.sqrt(s2 / (pb ** 2).sum(0)), F, J, ar
    def pentes(s, y, r): z = y - r * s.W @ y; b = np.linalg.lstsq(s.X, z, rcond=None)[0]; return b, ((z - s.X @ b) ** 2).mean()

h = np.random.default_rng(405); D = "donnees/"
print("1. Le lac de quatre villages, rho = 0,5, beta = 1, x = (3, 0, 0, 0) (exemple inventé)")
L4 = np.array([[0, .5, 0, .5], [.5, 0, .5, 0], [0, .5, 0, .5], [.5, 0, .5, 0]]); x4 = np.array([3., 0, 0, 0]); eps = np.array([0, 1., 3., -1.]); y4 = np.linalg.solve(np.eye(4) - .5 * L4, x4 + eps); print("   y =", y4, "Wy =", L4 @ y4, "Wx =", L4 @ x4, "W2x =", L4 @ L4 @ x4); v4, z4 = L4 @ y4, L4 @ x4; LAC = z4 @ y4 / (z4 @ v4), y4[1:] @ v4[1:] / (v4[1:] @ v4[1:]); print(f"   instrument Wx : {LAC[0]:.3f} ; moindres carrés : {LAC[1]:.3f}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T], [q["wilaya"] for q in T]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); X = np.column_stack([np.ones(N), urb / 10, ana / 10]); Z = SAR(W, X)
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}

print("\n2. Trois études"); ETU = {}; g = np.linspace(-5, 5, 20001)
def ens(ar, q, dl): ok = np.array([ar(v)[0] for v in g]) < Fisher.ppf(.95, q, dl); b = np.flatnonzero(np.diff(ok.astype(int))); return ok, [round(float(g[i]), 2) for i in b]
for q, y in Y.items():
    y = y[:, None]; r = Z.ml(y)[0]; b, s2 = Z.pentes(y[:, 0], r); iS, iC, m = Z.info(r, b, s2); H1 = np.column_stack([W @ X[:, 1:]]); res = {}
    for t, Hh in (("WX et W2X", None), ("WX", H1)):
        Zz = SAR(W, X, Hh); p, se, F, J, ar = Zz.dmc(y); ok, bo = ens(ar, Zz.q, N - 3 - Zz.q); res[t] = dict(r=p[0], se=se[0], F=F[0], J=J[0], p=chi2.sf(J[0], Zz.q - 1), ok=ok, bords=bo, q=Zz.q)
    ETU[q] = dict(ml=r, seml=1 / math.sqrt(iS + iC), iS=iS, iC=iC, part=iS / (iS + iC), m=m, b=b, s2=s2, **res); e = ETU[q]
    print(f"   {q:<10} vraisemblance {r:.2f} ({e['seml']:.2f}) ; information du signal {iS:.1f} sur {iS+iC:.1f}, soit {100*e['part']:.0f} % ; meilleur écart-type possible avec des instruments {1/math.sqrt(iS):.2f}")
    for t in res: e = res[t]; print(f"              {t:<10} doubles moindres carrés {e['r']:.2f} ({e['se']:.2f}) ; F {e['F']:.1f} ; Sargan {e['J']:.2f} (p = {e['p']:.2f}) ; valeurs non refusées (Anderson-Rubin) : bords {e['bords']}, 5 {'dedans' if e['ok'][-1] else 'dehors'}")
def essai(Z, X, b, s2, r, K, th=None, H=None):
    mu = X @ b + (0 if th is None else Z.W @ X[:, 1:] @ th); y = np.linalg.solve(Z.I - r * Z.W, mu[:, None] + math.sqrt(s2) * h.normal(size=(Z.n, K))); m = Z.ml(y); p, se, F, J, ar = Z.dmc(y); V = Z.W @ y; a, c = Z.M @ y, Z.M @ V; o = (a * c).sum(0) / (c * c).sum(0); q = Fisher.ppf(.95, Z.q, Z.n - Z.k - Z.q)
    return dict(ml=(np.median(m), m.std()), dmc=(np.median(p), np.subtract(*np.quantile(p, [.75, .25])) / 1.349), mco=np.median(o), F=np.median(F), cov=100 * (abs(p - r) < 1.96 * se).mean(), ar=100 * (ar(r) < q).mean(), sar=100 * (J > chi2.ppf(.95, Z.q - 1)).mean(), hors=100 * (abs(p) >= 1).mean(), F10=100 * (F > 10).mean(), p=p, m=m)
def dire(t, q): print(f"   {t:<26} F {q['F']:6.1f} ; médianes : moindres carrés {q['mco']:.2f}, doubles {q['dmc'][0]:.2f} (dispersion {q['dmc'][1]:.2f}), vraisemblance {q['ml'][0]:.2f} ({q['ml'][1]:.2f}) ; intervalles justes {q['cov']:.0f} %, Anderson-Rubin {q['ar']:.0f} % ; Sargan refuse {q['sar']:.0f} % ; hors de ]-1 ; 1[ {q['hors']:.0f} %")
print("\n3. 48 wilayas, chocs de l'industrie, rho = 0,5 : des pentes de plus en plus fortes, 20 000 cartes"); FORCE = {}; e = ETU["industrie"]
for f in (0, .5, 1, 2, 4): FORCE[f] = essai(Z, X, f * e["b"], e["s2"], .5, 20000); dire(f"pentes x {f}", FORCE[f])
def damier(c):
    I = np.arange(c * c).reshape(c, c); Q = np.zeros((c * c, c * c))
    for a, b in ((I[:, 1:], I[:, :-1]), (I[1:], I[:-1])): Q[a.ravel(), b.ravel()] = Q[b.ravel(), a.ravel()] = 1
    return Q / Q.sum(1, keepdims=True)
print("\n4. Damiers, x au hasard, beta = 1, sigma = 1, rho = 0,5, 4 000 cartes"); TAILLE = {}
for c in (10, 20, 30): n = c * c; XX = np.column_stack([np.ones(n), h.normal(size=n)]); U = SAR(damier(c), XX); TAILLE[n] = essai(U, XX, np.array([0, 1.]), 1., .5, 4000); iS, iC, _ = U.info(.5, np.array([0, 1.]), 1.); TAILLE[n]["part"] = iS / (iS + iC); TAILLE[n]["opt"] = 1 / math.sqrt(iS); dire(f"{n} cases", TAILLE[n]); print(f"{'':30}part du signal {100*iS/(iS+iC):.0f} % ; écart-type du meilleur instrument {1/math.sqrt(iS):.3f}, de la vraisemblance {1/math.sqrt(iS+iC):.3f}")
print("\n5. L'instrument agit aussi directement : 900 cases, theta x Wx dans le vrai modèle"); TH = {}
for t in (0, .1, .25, .5): TH[t] = essai(U, XX, np.array([0, 1.]), 1., .5, 2000, th=np.array([t])); dire(f"theta = {t}", TH[t])

print("\n6. PME et industrie : le résultat des instruments est-il celui d'un SAR ou d'un SLX ? 20 000 cartes de chaque sorte"); QUI = {}
for q in ("PME", "industrie", "eau"):
    e, y = ETU[q], Y[q]; XL = np.column_stack([X, W @ X[:, 1:]]); c = np.linalg.lstsq(XL, y, rcond=None)[0]; u2 = ((y - XL @ c) ** 2).mean(); t = e["WX et W2X"]["r"]; a = essai(Z, X, e["b"], e["s2"], e["ml"], 20000); b = essai(Z, X, c[:3], u2, 0, 20000, th=c[3:]); QUI[q] = dict(theta=c[3:], beta=c[1:3], sar=a, slx=b, psar=100 * (a["p"] >= t).mean(), pslx=100 * (b["p"] >= t).mean())
    print(f"   {q:<10} observé {t:.2f} ; si SAR : médiane {np.median(a['p']):.2f}, aussi grand dans {QUI[q]['psar']:.0f} % des cartes ; si SLX (rho = 0, theta = {c[3]:.2f} et {c[4]:.2f}) : médiane {np.median(b['p']):.2f}, {QUI[q]['pslx']:.0f} % ; vraisemblance dans ce cas {np.median(b['m']):.2f}")
print(f"\n7. Le F trompe sur une petite carte : sans aucun lien (pentes nulles), F médian {FORCE[0]['F']:.1f}, F > 10 dans {FORCE[0]['F10']:.0f} % des cartes de 48 wilayas"); v = ETU["industrie"]["m"] ** 2; o = np.argsort(-v); PART = 100 * v / v.sum(); print("   qui porte le levier, industrie :", ", ".join(f"{nom[i]} {PART[i]:.0f} %" for i in o[:6]), f"; les 10 premières {PART[o[:10]].sum():.0f} %")
