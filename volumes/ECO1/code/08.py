"""ECO1, chapitre 8 : conduire une première étude. NumPy seul.
   Depuis la racine du dépôt :  python volumes/ECO1/code/08.py      Le plan d'analyse, écrit avant : 08-plan.md"""
import csv, math
import numpy as np
np.set_printoptions(precision=3, suppress=True)
T45, T3 = 2.0141, 3.1824                                     # seuils de Student à 5 %, 45 et 3 degrés de liberté
def mco(X, y, p=None):
    """Pentes, écarts-types HC3, résidus, leviers. p : poids facultatifs."""
    q = np.ones(len(y)) if p is None else p / p.mean(); X, y = X * np.sqrt(q)[:, None], y * np.sqrt(q); A = np.linalg.inv(X.T @ X); b = A @ X.T @ y; e = y - X @ b; h = np.einsum("ij,jk,ik->i", X, A, X)
    return b, np.sqrt(np.diag(A @ (X.T * (e / (1 - h)) ** 2) @ X @ A)), e, h, A

print("1. Cinq villages sur une route (exemple inventé)"); x5, y5 = np.arange(1., 6), np.array([4., 3, 5, 2, 1]); X5 = np.column_stack([np.ones(5), x5]); b5, _, e5, h5, A5 = mco(X5, y5); s5 = math.sqrt(e5 @ e5 / 3 * A5[1, 1])
R5 = np.diag(np.ones(4), 1) + np.diag(np.ones(4), -1); R5 /= R5.sum(1, keepdims=True); I5 = e5 @ R5 @ e5 / (e5 @ e5); SANS5 = b5[1] - (A5 @ X5.T)[1] * e5 / (1 - h5)
print(f"pente {b5[1]:.2f} ({s5:.2f}), t = {b5[1] / s5:.2f}, seuil {T3:.2f} ; résidus {e5} ; Moran {I5:.2f}\npente en retirant chaque village : {SANS5}")

D, N = "donnees/", 48; lire = lambda f: list(csv.DictReader(open(D + f, encoding="utf8"))); T = lire("algerie/wilayas_2008.csv"); code, nom = [r["code"] for r in T], [r["wilaya"] for r in T]; pop, urb = (np.array([float(r[k]) for r in T]) for k in ("population", "urbanisation")); sud = np.array([r["zone"] == "Sud" for r in T]); C = np.zeros((N, N))
for r in lire("algerie/contiguite_48.csv"): i, j = code.index(r["code_i"]), code.index(r["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); L = lire("pme/pme_48.csv"); val = lambda a, k: np.array([float(r[k]) for r in L if r["periode"] == f"{a}-12"]); P = {a: val(a, "pme") for a in range(2003, 2023)}; taux = lambda a: 1000 * val(a, "creations") / P[a - 1]
la, lo = (np.radians([float(r[v]) for r in lire("algerie/points_48.csv")]) for v in ("lat_ville", "lon_ville")); KM = np.arccos(np.clip(np.sin(la)[:, None] * np.sin(la) + np.cos(la)[:, None] * np.cos(la) * np.cos(lo[:, None] - lo), -1, 1)); np.fill_diagonal(KM, 9); V5 = np.zeros((N, N)); V5[np.arange(N)[:, None], np.argsort(KM, 1)[:, :5]] = .2
u, d = urb / 10, np.log(1000 * P[2018] / pop); X = np.column_stack([np.ones(N), u, d])

print("\n2. Précision attendue, avec les années 2010 à 2014 seulement"); ATT = [mco(np.column_stack([np.ones(N), u, np.log(1000 * P[a - 1] / pop)]), taux(a) - taux(a - 1))[1][1] for a in range(2010, 2015)]; print(f"écart-type de la pente : {min(ATT):.2f} à {max(ATT):.2f}, moyenne {np.mean(ATT):.2f} ; effet détectable {2.8 * np.mean(ATT):.1f}")

print("\n3. Décrire : créations pour 1 000 PME"); TX = {a: taux(a) for a in (2017, 2019, 2020, 2021, 2022)}; PAYS = {a: 1000 * val(a, "creations").sum() / P[a - 1].sum() for a in TX}
for a in TX: print(f"{a} : pays {PAYS[a]:.1f} ; wilayas : moyenne {TX[a].mean():.1f}, minimum {TX[a].min():.1f} ({nom[TX[a].argmin()]}), maximum {TX[a].max():.1f} ({nom[TX[a].argmax()]}) ; créations {int(val(a, 'creations').sum())}")
y = TX[2020] - TX[2019]; o = np.argsort(y); print("plus fortes baisses :", [(nom[i], round(float(y[i]), 1)) for i in o[:5]], "\nplus faibles :", [(nom[i], round(float(y[i]), 1)) for i in o[-5:]])
ecart = P[2020] - (P[2019] + val(2020, "creations") - val(2020, "radiations") + val(2020, "reactivations")); print("comptes qui ne se bouclent pas en 2020 :", [(nom[i], int(ecart[i])) for i in np.flatnonzero(ecart)])

h = np.random.default_rng(8); PERM = [h.permutation(N) for _ in range(9999)]
def moran(e, W=W): e = e - e.mean(); I = lambda v: v @ W @ v / (v @ v); i = I(e); return i, (1 + sum(I(e[p]) >= i for p in PERM)) / 10000
def erreurs(X, y, W):
    n = len(y); om = np.linalg.eigvals(W); I = np.eye(n)
    def en(l): A = I - l * W; Z, z = A @ X, A @ y; B = np.linalg.inv(Z.T @ Z); b = B @ Z.T @ z; e = z - Z @ b; return -n / 2 * np.log(e @ e / n) + np.log(1 - l * om).real.sum(), l, b, np.sqrt(e @ e / n * np.diag(B))
    G = np.linspace(-.95, .98, 97)
    for _ in range(4): k = int(np.argmax([en(l)[0] for l in G])); G = np.linspace(G[max(k - 1, 0)], G[min(k + 1, len(G) - 1)], 21)
    return max((en(l) for l in G), key=lambda q: q[0])
print("\n4. Le calcul principal : y = t(2020) - t(2019), pente pour 10 points d'urbanisation"); b, s, e, lev, A = mco(X, y); PRI = (b[1], s[1]); print(f"pente {b[1]:.2f} ({s[1]:.2f}), t = {b[1] / s[1]:.2f}, intervalle {b[1] - T45 * s[1]:.2f} à {b[1] + T45 * s[1]:.2f} ; densité {b[2]:.2f} ({s[2]:.2f}) ; R2 = {1 - e @ e / ((y - y.mean()) ** 2).sum():.2f}")
MOR = {"y": moran(y), "résidus": moran(e)}; print("Moran :", {k: (round(float(i), 3), float(p)) for k, (i, p) in MOR.items()})

print("\n5. Les contrôles annoncés"); CON = {}; yp, Xp = TX[2019] - TX[2017], np.column_stack([np.ones(N), u, np.log(1000 * P[2016] / pop)]); g, ns, ok = P[2019] >= 2000, ~sud, ecart == 0
def note(k, b, s): CON[k] = (b, s); print(f"{k:<44}{b:>7.2f} ({s:.2f})")
q = mco(Xp, yp); note("placebo, 2019 moins 2017", q[0][1], q[1][1]); q = mco(X, y, P[2019]); note("pondéré par le nombre de PME", q[0][1], q[1][1])
for k, m in ((f"sans les {(~g).sum()} wilayas de moins de 2 000 PME", g), (f"sans les {sud.sum()} wilayas du Sud", ns), (f"sans les {(~ok).sum()} comptes non bouclés", ok)): q = mco(X[m], y[m]); note(k, q[0][1], q[1][1])
q = mco(np.column_stack([X, W @ u]), y); note("avec l'urbanisation des voisines", q[0][1], q[1][1]); note("  effet de l'urbanisation des voisines", q[0][3], q[1][3])
for k, w in (("erreurs spatiales, frontières", W), ("erreurs spatiales, 5 plus proches", V5)): q = erreurs(X, y, w); note(f"{k}, l = {q[1]:.2f}", q[2][1], q[3][1])
SANS = b[1] - (A @ X.T)[1] * e / (1 - lev); print(f"en retirant une wilaya : de {SANS.min():.2f} (sans {nom[SANS.argmin()]}) à {SANS.max():.2f} (sans {nom[SANS.argmax()]})")
q = mco(np.column_stack([np.ones(N), u, np.log(1000 * P[2019] / pop)]), TX[2021] - TX[2020]); REB = (q[0][1], q[1][1]); print(f"rebond, 2021 moins 2020 : {REB[0]:.2f} ({REB[1]:.2f})")

juin = {k: np.array([float(r[k]) for r in L if r["periode"] == "2020-06"]) for k in ("creations", "radiations", "reactivations")}; REC = {k: np.flatnonzero(val(2020, k) < juin[k]) for k in juin}; print("\n6. Hors du plan : cumuls de fin 2020 inférieurs à ceux de juin 2020 :", {k: [(nom[i], int(juin[k][i]), int(val(2020, k)[i])) for i in REC[k]] for k in REC}); HOR = {}
for k, l in (("sans El Bayadh", REC["creations"]), ("sans les quatre wilayas", np.unique(np.concatenate(list(REC.values()))))): m = np.ones(N, bool); m[l] = False; q = mco(X[m], y[m]); HOR[k] = (q[0][1], q[1][1], int((~m).sum())); print(f"{k} : {HOR[k][0]:.2f} ({HOR[k][1]:.2f})")

print("\n7. Le même travail sans plan : toutes les combinaisons"); an = np.array([float(r["analphabetisme"]) for r in T]); ind = np.array([float(r["emploi"]) for r in lire("pme/industrie_2014.csv")]); aj = np.array([float(r["projets"]) for r in lire("pme/ansej_48.csv") if r["periode"] == "2013-06"])
st = lambda v: (v - v.mean()) / v.std(); VAR = {"urbanisation": urb, "analphabétisme": an, "population": np.log(pop), "densité de PME": d, "emploi industriel par habitant": np.log(ind / pop), "projets ANSEJ par habitant": np.log(aj / pop)}
net = lambda a: 1000 * (P[a] - P[a - 1]) / P[a - 1]; RESU = {"écart des taux de création": y, "variation des créations en %": 100 * (val(2020, "creations") / val(2019, "creations") - 1), "écart des taux de croissance": net(2020) - net(2019)}
CTR = {"aucun contrôle": [], "contrôle densité": ["densité de PME"], "contrôle analphabétisme": ["analphabétisme"], "contrôle Sud": ["Sud"]}; ECH = {"48 wilayas": np.ones(N, bool), "sans le Sud": ~sud}; PLANS = []
for v in VAR:
    for c, l in CTR.items():
        if v in l: continue
        for s_, m in ECH.items():
            if c == "contrôle Sud" and s_ != "48 wilayas": continue
            Z = np.column_stack([np.ones(m.sum()), st(VAR[v])[m]] + [(sud * 1. if k == "Sud" else st(VAR[k]))[m] for k in l]); B = np.linalg.inv(Z.T @ Z); H = B @ Z.T; PLANS.append(((v, c, s_), m, H[1], Z, H, 1 - np.einsum("ij,ji->i", Z, H)))
def tous(Y):
    """t de chaque combinaison ; Y : 48 x essais x 3 résultats."""
    o = []
    for _, m, h1, Z, H, k in PLANS: V = Y[m]; b = np.tensordot(h1, V, 1); E = V - np.tensordot(Z, np.tensordot(H, V, 1), 1); o.append(b / np.sqrt(np.tensordot((h1 / k) ** 2, E * E, 1)))
    return np.array(o)
YY = np.column_stack(list(RESU.values())); tv = tous(YY[:, None, :])[:, 0]; NC = tv.size; i, j = np.unravel_index(np.abs(tv).argmax(), tv.shape); NET = int((abs(tv) > 2.02).sum()); h = np.random.default_rng(80); FP = np.concatenate([np.abs(tous(np.stack([YY[h.permutation(N)] for _ in range(500)], 1))) for _ in range(10)], 1)
MAX = FP.max((0, 2)); AUM = 100 * (MAX > 2.02).mean(); PM = (1 + (MAX >= abs(tv).max()).sum()) / (len(MAX) + 1); print(f"{NC} calculs, {NET} « nets » à 5 % ; le plus beau : {list(RESU)[j]}, {PLANS[i][0]}, t = {tv[i, j]:.2f}\nsi rien n'est lié (5 000 cartes mélangées) : au moins un résultat « net » dans {AUM:.0f} % des cas ; un t aussi grand que le plus beau : {100 * PM:.1f} %")
for k in np.argsort(-np.abs(tv).ravel())[:8]: a, c = np.unravel_index(k, tv.shape); print(f"   t = {tv[a, c]:>5.2f}   {list(RESU)[c]:<30} {' ; '.join(PLANS[a][0])}")
