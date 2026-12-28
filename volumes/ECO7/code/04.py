"""ECO7, chapitre 4 : les archers et la cible effacée. Le biais de paramètres incidents. NumPy, quelques secondes.
   Depuis la racine du dépôt :  python volumes/ECO7/code/04.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(704); np.set_printoptions(precision=3, suppress=True); GR = np.linspace(-.95, .95, 1901); Z0 = 950
def tare(z): return z - z.mean(0) - z.mean(1, keepdims=True) + z.mean()

print("1. Trois archers, deux flèches chacun (exemple inventé)"); F3 = np.array([[4, 6], [10, 14], [19, 21.]]); S3 = ((F3 - F3.mean(1, keepdims=True)) ** 2).sum(); print(f"   somme des carrés {S3:.0f} ; divisée par 6 : {S3/6:.0f} ; divisée par 3 : {S3/3:.0f}")
NS = {(N, T): float(((e := h.normal(size=(20000 // N, N, T))) - e.mean(2, keepdims=True)).var(axis=2).mean()) for N in (10, 100, 1000) for T in (2, 5, 20)}; print("   vraie variance 1, estimée : " + " ; ".join(f"{N} archers, {T} flèches {v:.2f}" for (N, T), v in NS.items()))
Q4 = np.array([3, 1, -1, -3.]); print("   quatre communes, toutes voisines : restes", Q4, ", moyenne des trois autres", (Q4.sum() - Q4) / 3)

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom, zone = [q["code"] for q in T0], [q["wilaya"] for q in T0], np.array([q["zone"] for q in T0]); pop = np.array([float(q["population"]) for q in T0]); C = np.zeros((48, 48))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
class Carte:
    """Une carte : W normalisée par ligne, ln|I - rho W|, et le même terme privé de la direction commune."""
    def __init__(s, C): s.C, s.N = C, len(C); s.W = C / C.sum(1, keepdims=True); s.L = np.log(1 - np.outer(GR, np.linalg.eigvals(s.W).real)).sum(1); s.LC = s.L - np.log(1 - GR); s.regle = -1 / np.trace(s.W @ s.W + s.W.T @ s.W)
def sar(Y, X, K, corr):
    """SAR à effets fixes de territoire et de date. corr = False : vraisemblance directe. corr = True : vraisemblance corrigée."""
    T, N = Y.shape; y, v = tare(Y).ravel(), tare(Y @ K.W.T).ravel(); b0 = b1 = 0; x = 0
    if X is not None: x = tare(X).ravel(); q = x @ x; b0, b1 = x @ y / q, x @ v / q
    u, w = y - b0 * x, v - b1 * x; S = u @ u - 2 * GR * (u @ w) + GR ** 2 * (w @ w); d = (N - 1) * (T - 1) if corr else N * T; l = ((T - 1) * K.LC if corr else T * K.L) - d / 2 * np.log(S); k = min(max(l.argmax(), 1), len(l) - 2); r = GR[k] + .001 * (l[k - 1] - l[k + 1]) / 2 / (l[k - 1] - 2 * l[k] + l[k + 1]); ok = GR[2 * (l[k] - l) < 3.8415]
    return dict(r=float(r), a=float(ok[0]), c=float(ok[-1]), b=float(b0 - r * b1), LR=float(2 * (l[k] - l[Z0])), s=math.sqrt(S[k] / d))
ALG = Carte(C)

print("\n2. Des mondes où l'on connaît la réponse : 48 wilayas, effets de wilaya et de date")
def essais(K, T, r, R=2000, ch=None):
    A = np.linalg.inv(np.eye(K.N) - r * K.W); ch = np.eye(T) if ch is None else ch; o = []
    for _ in range(R):
        y = ch @ h.normal(size=(T, K.N)) @ A.T; o.append([f(sar(y, None, K, c)) for c in (0, 1) for f in (lambda q: q["r"], lambda q: q["LR"] > 3.8415, lambda q: q["a"] <= r <= q["c"], lambda q: q["s"] ** 2)])
    m = np.mean(o, 0); return dict(direct=m[:4], corr=m[4:], sd=float(np.std([q[4] for q in o])))
SIM = {(r, T): essais(ALG, T, r) for r in (0, .3) for T in (2, 5, 11, 40)}
for (r, T), q in SIM.items(): print(f"   vrai rho {r:.1f}, {T:>2} dates : direct {q['direct'][0]:.3f}, corrigé {q['corr'][0]:.3f} ; " + (f"étoile à tort {100*q['direct'][1]:.0f} % et {100*q['corr'][1]:.0f} %" if r == 0 else f"le bon rho dans l'intervalle à 95 % : {100*q['direct'][2]:.0f} % et {100*q['corr'][2]:.0f} %") + f" ; variance {q['direct'][3]:.2f} et {q['corr'][3]:.2f}")

print("\n3. La règle : biais proche de -1 / trace(W² + W'W), sans écho, 5 dates")
def grille(m):
    C = np.zeros((m * m, m * m))
    for i in range(m * m):
        a, b = divmod(i, m)
        if b < m - 1: C[i, i + 1] = C[i + 1, i] = 1
        if a < m - 1: C[i, i + m] = C[i + m, i] = 1
    return C
ZON = {"Algérie": np.ones(48, bool), "Nord": zone == "Nord", "Hauts Plateaux": ~np.isin(zone, ["Nord", "Sud"]), "Sud": zone == "Sud"}; REG = {}
for n, K in [(n, Carte(C[np.ix_(z, z)])) for n, z in ZON.items()] + [(f"grille de {m*m}", Carte(grille(m))) for m in (4, 7, 15)]: q = essais(K, 5, 0, 1500); REG[n] = K.N, K.C.sum(1).mean(), K.regle, q["direct"][0], q["corr"][0], 100 * q["direct"][1]; print(f"   {n:<15} N = {K.N:>3}, {K.C.sum(1).mean():.1f} voisines ; règle {K.regle:.3f}, simulé {q['direct'][0]:.3f}, corrigé {q['corr'][0]:.3f} ; étoile à tort {REG[n][5]:.0f} %")

print("\n4. Nos données"); R0 = lire("pme/pme_48.csv"); PM = {(q["periode"], q["code"]): float(q["pme"]) for q in R0}; J = {(q["periode"], q["code"]): float(q["projets"]) for q in lire("pme/ansej_48.csv")}; DA = sorted({k[0] for k in J}); E = np.zeros((12, 48))
for q in lire("eau/credits_48.csv"): E[int(q["annee"]) - 2006, code.index(q["code"])] += float(q["consommation_kda"])
par = lambda d, P: np.log(1000 * np.array([[d[a, c] for c in code] for a in P]) / pop); DEC = [f"{a}-12" for a in range(2003, 2023)]; EA = np.log(1000 * E / pop); ETU = {"PME, avec ANSEJ": (par(PM, DA), par(J, DA)), "PME, 20 ans": (par(PM, DEC), None), "crédits d'eau": (EA, None)}; RES = {}
for n, (y, x) in ETU.items(): RES[n] = [sar(y, x, ALG, c) for c in (0, 1)]; print(f"   {n:<16} " + " ; ".join(f"{t} rho {q['r']:.2f} (de {q['a']:.2f} à {q['c']:.2f}), LR {q['LR']:.1f}, effet total x{1/(1-q['r']):.2f}" + (f", pente {q['b']:.3f}, écart-type {q['s']:.4f}" if x is not None else "") for t, q in zip(("direct", "corrigé"), RES[n])))
an = np.array([int(q[:4]) + int(q[5:]) / 12 for q in DA]); IN = essais(ALG, 11, 0, 3000, np.linalg.cholesky(.9 ** np.abs(an[:, None] - an))); print(f"   sans écho, mais avec un reste qui garde 90 % d'une année à l'autre : corrigé {IN['corr'][0]:.3f}, étoile à tort {100*IN['direct'][1]:.0f} % et {100*IN['corr'][1]:.0f} %, dispersion {IN['sd']:.3f}")
