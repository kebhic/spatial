"""ECO1, chapitre 7 : corrélation spatiale n'est pas causalité. NumPy seul.
   Depuis la racine du dépôt :  python volumes/ECO1/code/07.py"""
import csv
import numpy as np
np.set_printoptions(precision=3, suppress=True)

print("1. Six communes : nombre d'entreprises sans aide, avec aide (exemple inventé ; l'aide ajoute 2 partout)")
sans, aide, avant = np.array([8, 9, 10, 3, 4, 5.]), np.array([1, 1, 1, 0, 0, 0]), np.array([6, 7, 8, 1, 2, 3.]); vu = sans + 2 * aide; ec = lambda v: v[aide == 1].mean() - v[aide == 0].mean()
print(f"écart observé {ec(vu):.0f} = effet 2 + biais de sélection {ec(sans):.0f} ; écart avant {ec(avant):.0f} ; double différence {ec(vu) - ec(avant):.0f}")

D, N = "donnees/", 48; lire = lambda f: list(csv.DictReader(open(D + f, encoding="utf8"))); T = lire("algerie/wilayas_2008.csv"); code = [r["code"] for r in T]; pop = np.array([float(r["population"]) for r in T]); C = np.zeros((N, N))
for r in lire("algerie/contiguite_48.csv"): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); P, A = {}, {}
for f, d, k in (("pme", P, "pme"), ("ansej", A, "projets")):
    for r in lire(f"pme/{f}_48.csv"): d.setdefault(r["periode"], np.zeros(N))[code.index(r["code"])] = int(r[k])
proj = A["2013-06"] - A["2011-06"]; x = 1000 * proj / pop; dens = lambda a: 1000 * P[f"{a}-12"] / pop; crois = lambda a, b: 100 * np.log(P[f"{b}-12"] / P[f"{a}-12"]) / (b - a); avt, apr = crois(2003, 2010), crois(2010, 2014); SAI = code.index("20")
def mco(X, y): A_ = np.linalg.inv(X.T @ X); b = A_ @ X.T @ y; e = y - X @ b; return b, np.sqrt(e @ e / (len(y) - X.shape[1]) * np.diag(A_))
def pente(y, garde=None): g = np.ones(N, bool) if garde is None else garde; b, s = mco(np.column_stack([un, x])[g], y[g]); return b[1], s[1]

print("\n2. Projets de l'ANSEJ et PME, 48 wilayas. Projets financés de juin 2011 à juin 2013 :", int(proj.sum()), "; cumul :", int(A["2011-06"].sum()), "puis", int(A["2013-06"].sum()))
r_ = lambda a, b: np.corrcoef(a, b)[0, 1]; COR = (r_(proj, P["2014-12"]), r_(proj, pop), r_(P["2014-12"], pop)); print(f"nombres bruts : corrélation projets-PME {COR[0]:.2f} ; projets-population {COR[1]:.2f} ; PME-population {COR[2]:.2f}")
sauf = np.arange(N) != SAI; Q = {"densité fin 2014": dens(2014), "densité fin 2010": dens(2010), "densité fin 2003": dens(2003), "croissance 2003-2010 (avant)": avt, "croissance 2010-2014 (après)": apr, "double différence": apr - avt}; RES = {}
print(f"{'on explique...':<32}{'48 wilayas':>18}{'sans Saïda':>18}")
for n, y in Q.items(): RES[n] = (*pente(y), *pente(y, sauf)); print("{:<32}{:>9.2f} ({:.2f}) {:>9.2f} ({:.2f})".format(n, *RES[n]))
LOG = {a: pente(100 * np.log(dens(a)))[0] for a in (2003, 2010, 2014)}; print("un projet de plus pour 1 000 habitants va avec une densité de PME plus forte de", {a: f"{v:.1f} %" for a, v in LOG.items()})

print("\n3. Et les projets des voisines ?  y = a + b x + c Wx"); h = np.random.default_rng(7); VOI = {}
for n, y in (("croissance avant", avt), ("croissance après", apr), ("double différence", apr - avt)):
    b, s = mco(np.column_stack([un, x, W @ x]), y); q = []
    for _ in range(9999): p = h.permutation(N); q.append(np.linalg.lstsq(np.column_stack([un, x, W[np.ix_(p, p)] @ x]), y, rcond=None)[0][2])
    VOI[n] = (b[2], s[2], (1 + (np.abs(q) >= abs(b[2])).sum()) / 10000); print(f"{n:<20} voisines {b[2]:>6.2f} ({s[2]:.2f}), p = {VOI[n][2]:.3f} par fausses cartes")

print("\n4. Quatre mondes simulés, 20 000 pays de 48 territoires ; pente moyenne trouvée par trois méthodes"); SIM = {}; R = 20000; z = lambda: h.normal(size=(R, N)); st = lambda v: (v - v.mean(1, keepdims=True)) / v.std(1, keepdims=True)
print(f"{'':<44}{'vrai effet':>11}{'niveau':>9}{'après':>9}{'double diff.':>14}")
for n in ("aide au hasard, effet réel", "aide là où il y a déjà des entreprises", "aide là où un accident vient de se produire", "aide là où la croissance est durable"):
    base, u, v, t = 3 * z(), z(), z(), z(); tau = .5 if n.endswith("réel") else 0
    d = st(z() if tau else base + 3 * z() if "déjà" in n else -u + z() if "accident" in n else t + z()); durable = t if "durable" in n else 0; a, b = durable + u, durable + v + tau * d; f = lambda y: ((y - y.mean(1, keepdims=True)) * d).mean(1).mean(); SIM[n] = (tau, f(base + a + b), f(b), f(b - a)); print("{:<44}{:>11.1f}{:>9.2f}{:>9.2f}{:>14.2f}".format(n, *SIM[n]))
