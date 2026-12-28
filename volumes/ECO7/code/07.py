"""ECO7, chapitre 7 : la pluie et les parapluies. Facteurs communs et dépendance transversale. NumPy, quelques secondes.
   Depuis la racine du dépôt :  python volumes/ECO7/code/07.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(707); np.set_printoptions(precision=2, suppress=True); GR = np.linspace(-.9, .95, 741); Z0 = np.abs(GR).argmin()
def tare(z): return z - z.mean(0) - z.mean(1, keepdims=True) + z.mean()

print("1. Quatre communes en ligne, trois années de pluie (exemple inventé)"); W4 = np.array([[0, 1, 0, 0], [.5, 0, .5, 0], [0, .5, 0, .5], [0, 0, 1, 0]]); F4 = np.array([1, 2, 3.])
for n, c in (("petits parapluies chez A et B", [2, 2, 0, 0]), ("un sur deux", [2, 0, 2, 0])): z = tare(np.outer(F4, c)); print(f"   {n} : après la tare, année 1 {z[0].astype(int)}, ressemblance avec les voisines {(z * (z @ W4.T)).sum() / (z * z).sum():.2f}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop = np.array([float(q["population"]) for q in T0]); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); LC = np.log(1 - np.outer(GR, np.linalg.eigvals(W).real)).sum(1) - np.log(1 - GR); PM = {(q["periode"], q["code"]): float(q["pme"]) for q in lire("pme/pme_48.csv")}; Y = np.log(1000 * np.array([[PM[f"{a}-12", k] for k in code] for a in range(2003, 2023)]) / pop); E = np.zeros((12, N))
for q in lire("eau/credits_48.csv"): E[int(q["annee"]) - 2006, code.index(q["code"])] += float(q["consommation_kda"])
ETU = {"PME": Y, "eau": np.log(1000 * E / pop)}; HP = np.triu_indices(N, 1); moran = lambda z: float((c := z - z.mean()) @ W @ c / (c @ c))
def liens(Z):
    """Corrélations de toutes les paires de wilayas : moyenne, moyenne sans le signe, et test CD de Pesaran."""
    r = np.corrcoef(Z.T)[HP]; return float(r.mean()), float(np.abs(r).mean()), math.sqrt(2 * len(Z) / N / (N - 1)) * float(r.sum())
def pluie(Z): f = Z.mean(1) - Z.mean(); return f, f @ (Z - Z.mean(0)) / (f @ f)                      # la moyenne du pays, et la sensibilité de chaque wilaya

print("\n2. Toutes les paires de wilayas"); LI, SE = {}, {}
for n, Z in ETU.items():
    f, b = pluie(Z); u = Z - Z.mean(0) - np.outer(f, b); LI[n] = [liens(z) for z in (Z, tare(Z), u)]; pm = 100 * np.mean([moran(h.permutation(b)) >= moran(b) for _ in range(4000)]); SE[n] = b, moran(b), pm
    for t, q in zip(("brut", "après la tare", "après la pluie"), LI[n]): print(f"   {n:<4}{t:<15} corrélation moyenne {q[0]:.2f}, sans le signe {q[1]:.2f}, test CD {q[2]:.1f}")
    o = np.argsort(b); print(f"   {n:<4}sensibilité à la moyenne du pays : de {b.min():.2f} à {b.max():.2f} ; Moran {moran(b):.2f} (dépassé par hasard dans {pm:.1f} %) ; faibles : " + ", ".join(f"{nom[i]} {b[i]:.2f}" for i in o[:4]) + " ; fortes : " + ", ".join(f"{nom[i]} {b[i]:.2f}" for i in o[::-1][:4]))
print(f"   sans aucun lien, sans le signe : environ {math.sqrt(2/math.pi/19):.2f} avec 20 ans, {math.sqrt(2/math.pi/11):.2f} avec 12 ans")

def sar(Z, retire=None, passe=False):
    """SAR à effets fixes, vraisemblance corrigée. retire : None, "moyenne" (moyennes du pays), ou un nombre k de facteurs. passe : on ajoute y(t-1) et W y(t-1)."""
    y, X = (Z[1:], [Z[:-1], Z[:-1] @ W.T]) if passe else (Z, []); T = len(y); a, b = tare(y), tare(y @ W.T); Q = np.zeros((T, 0))
    if retire == "moyenne": Q = np.linalg.qr(np.column_stack([z.mean(1) - z.mean() for z in [y] + X[:1]]))[0]
    elif retire: Q = np.linalg.svd(a)[0][:, :retire]
    net = lambda z: (z - Q @ (Q.T @ z)).ravel(); a, b = net(a), net(b); t = T - 1 - Q.shape[1]; tau = np.nan
    if X: M = np.column_stack([net(tare(x)) for x in X]); A = np.linalg.pinv(M); p, q = A @ a, A @ b; a, b = a - M @ p, b - M @ q
    l = t * LC - (N - 1) * t / 2 * np.log(a @ a - 2 * GR * (a @ b) + GR ** 2 * (b @ b)); k = min(max(l.argmax(), 1), len(GR) - 2); r = GR[k] + (GR[1] - GR[0]) * (l[k - 1] - l[k + 1]) / 2 / (l[k - 1] - 2 * l[k] + l[k + 1]); ok = GR[2 * (l[k] - l) < 3.8415]
    return dict(r=float(r), a=float(ok[0]), c=float(ok[-1]), LR=float(2 * (l[k] - l[Z0])), tau=float(p[0] - r * q[0]) if X else np.nan)

print("\n3. L'écho, selon ce que l'on retire"); MET = (None, "moyenne", 1, 2, 3); TIT = ("effets fixes", "moyenne du pays", "1 facteur", "2 facteurs", "3 facteurs"); RES = {}
for n, Z in ETU.items():
    RES[n] = [sar(Z, m) for m in MET]
    for t, q in zip(TIT, RES[n]): print(f"   {n:<4}{t:<16} rho {q['r']:.2f} (de {q['a']:.2f} à {q['c']:.2f}), LR {q['LR']:.1f}")
DYN = [sar(Y, m, True) for m in MET[:2]]; [print(f"   PME, avec l'élan, {t:<16} rho {q['r']:.2f} (de {q['a']:.2f} à {q['c']:.2f}), LR {q['LR']:.1f}, tau {q['tau']:.2f}") for t, q in zip(TIT, DYN)]
s = np.linalg.svd(tare(Y))[1] ** 2; PAR = 100 * s[:4] / s.sum(); print("   PME après la tare, part de chaque facteur en % :", PAR.round(0))

print("\n4. Des mondes où l'on connaît la réponse : 48 wilayas, 19 ans, vrais parapluies des PME"); g = SE["PME"][0]
def monde(r, fac): return h.normal(size=(19, N)) @ np.linalg.inv(np.eye(N) - r * W).T + fac * np.outer(h.normal(size=19), g)
MON = {}
for n, r, fac in (("rien", 0, 0), ("pluie seule", 0, 5), ("écho seul", .3, 0), ("pluie et écho", .3, 5)):
    q = np.array([[(e := sar(Z, m))["r"], e["LR"] > 3.8415] for Z in (monde(r, fac) for _ in range(500)) for m in MET]).reshape(500, len(MET), 2).mean(0); MON[n] = q; print(f"   {n:<14}: " + " ; ".join(f"{t} {a:.2f} ({100*b:.0f} %)" for t, (a, b) in zip(TIT, q)))

print("\n5. La moyenne du pays bouge-t-elle ? Écart-type de la moyenne de N territoires"); VAR = {}
for n in (4, 16, 64, 256):
    k = int(math.sqrt(n)); S = np.zeros((n, n))
    for i in range(n):
        a, b = divmod(i, k)
        for u, v in ((a, (b + 1) % k), ((a + 1) % k, b)): S[i, u * k + v] += 1; S[u * k + v, i] += 1
    S = S / S.sum(1, keepdims=True); e = h.normal(size=(4000, n)); VAR[n] = (e @ np.linalg.inv(np.eye(n) - .3 * S).T).mean(1).std(), (e + np.outer(h.normal(size=4000), 1 + .5 * h.normal(size=n))).mean(1).std()
print("   " + " ; ".join(f"N = {n} : écho {a:.2f}, pluie {b:.2f}" for n, (a, b) in VAR.items()))
