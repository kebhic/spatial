"""ECO7, chapitre 6 : le vélo et son élan. Panels dynamiques. NumPy, quelques secondes.
   Depuis la racine du dépôt :  python volumes/ECO7/code/06.py"""
import csv, itertools, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(706); np.set_printoptions(precision=3, suppress=True); GR = np.linspace(-.9, .95, 741); Z0 = np.abs(GR).argmin(); inv = np.linalg.inv
def tare(z): return z - z.mean(0) - z.mean(1, keepdims=True) + z.mean()

print("1. Huit communes jouent à pile ou face : aucun élan (exemple inventé)"); P8 = np.array(list(itertools.product((1, -1), repeat=3)), float).T; x8, y8 = P8[:-1] - P8[:-1].mean(0), P8[1:] - P8[1:].mean(0); print(f"   somme des produits {(x8*y8).sum():.0f}, somme des carrés {(x8**2).sum():.0f} : inertie trouvée {(x8*y8).sum()/(x8**2).sum():.2f}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop = np.array([float(q["population"]) for q in T0]); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); LC = np.log(1 - np.outer(GR, np.linalg.eigvals(W).real)).sum(1) - np.log(1 - GR); PM = {(q["periode"], q["code"]): float(q["pme"]) for q in lire("pme/pme_48.csv")}; Y = np.log(1000 * np.array([[PM[f"{a}-12", k] for k in code] for a in range(2003, 2023)]) / pop); E = np.zeros((12, N))
for q in lire("eau/credits_48.csv"): E[int(q["annee"]) - 2006, code.index(q["code"])] += float(q["consommation_kda"])
EAU = np.log(1000 * E / pop)
def net(z, pente):
    z = tare(z)
    if pente: u = np.arange(len(z)) - (len(z) - 1) / 2; z = z - np.outer(u, u @ z / (u @ u))
    return z.ravel()
def modele(Y, dyn=True, plus=(), pente=False, marges=True):
    """SAR à effets fixes de wilaya et de date, vraisemblance corrigée (chapitre 4). dyn : on ajoute y(t-1) et W y(t-1). pente : une tendance par wilaya."""
    y, l = Y[1:], Y[:-1]; T = len(y); XS = ([l, l @ W.T] if dyn else []) + list(plus); a, b = net(y, pente), net(y @ W.T, pente); u, w = a, b; d = (N - 1) * (T - 1 - pente)
    if XS: Z = np.column_stack([net(x, pente) for x in XS]); Q = inv(Z.T @ Z); b0, b1 = Q @ (Z.T @ a), Q @ (Z.T @ b); u, w = a - Z @ b0, b - Z @ b1
    L = (T - 1 - pente) * LC - d / 2 * np.log(u @ u - 2 * GR * (u @ w) + GR ** 2 * (w @ w)); k = min(max(L.argmax(), 1), len(GR) - 2); r = GR[k] + (GR[1] - GR[0]) * (L[k - 1] - L[k + 1]) / 2 / (L[k - 1] - 2 * L[k] + L[k + 1]); e = u - r * w; o = dict(r=float(r), LR=float(2 * (L[k] - L[Z0])), e=e.reshape(T, N), u=u.reshape(T, N), s=math.sqrt(e @ e / d), b=b0 - r * b1 if XS else np.zeros(0))
    if marges: ok = GR[2 * (L[k] - L) < 3.8415]; o |= dict(a=float(ok[0]), c=float(ok[-1]))
    if marges and XS: g = (Z * e[:, None]).reshape(T, N, -1).sum(0); o["se"] = np.sqrt(np.diag(Q @ (g.T @ g) @ Q) * N / (N - 1))
    return o
auto = lambda e: float((e[1:] * e[:-1]).sum() / (e ** 2).sum())

print("\n2. Les PME, fin 2004 à fin 2022 : sans élan, avec élan"); ST, DY, TE = modele(Y, False), modele(Y), modele(Y, pente=True)
for n, q in (("sans élan", ST), ("avec élan", DY), ("élan et pentes", TE)): print(f"   {n:<15} rho {q['r']:.2f} (de {q['a']:.2f} à {q['c']:.2f}), LR {q['LR']:.1f} ; " + (f"tau {q['b'][0]:.3f} ({q['se'][0]:.3f}), eta {q['b'][1]:.3f} ({q['se'][1]:.3f}) ; " if len(q["b"]) else "") + f"erreur type {q['s']:.3f} ; ressemblance du reste d'une année à l'autre {auto(q['e']):.2f}")
PE = {n: modele(z) for n, z in (("2003-2012", Y[:10]), ("2012-2022", Y[9:]))}; print("   par période : " + " ; ".join(f"{n} tau {q['b'][0]:.2f}, rho {q['r']:.2f} (LR {q['LR']:.1f})" for n, q in PE.items()))

moran = lambda z: float((c := z - z.mean()) @ W @ c / (c @ c)); signes = lambda e: float((np.diff(np.sign(e), axis=0) != 0).sum(0).mean()); GEO = {n: (float(np.mean([moran(z) for z in q["u"]])), signes(q["u"])) for n, q in (("sans", ST), ("avec", DY))}; print("   le reste, écho fermé : " + " ; ".join(f"{n} élan, Moran moyen {m:.2f}, changements de signe par wilaya en 19 ans {k:.1f}" for n, (m, k) in GEO.items()))
print("\n3. Des mondes où l'élan vaut 0,90, sans aucun écho, en régime de croisière : 48 wilayas")
def croisiere(t, T): y = [h.normal(size=N) / math.sqrt(1 - t * t)]; [y.append(t * y[-1] + h.normal(size=N)) for _ in range(T)]; return np.array(y)
CR = {}
for T in (2, 5, 11, 19, 40):
    q = [(lambda d, s: (d["b"][0], d["r"], d["LR"] > 3.8415, s["LR"] > 3.8415))(modele(z, marges=False), modele(z, False, marges=False)) for z in (croisiere(.9, T) for _ in range(1000))]; CR[T] = np.mean(q, 0); print(f"   {T:>2} années : tau trouvé {CR[T][0]:.2f} ; étoile à tort sur l'écho : sans élan {100*CR[T][3]:.0f} %, avec élan {100*CR[T][2]:.0f} %")

print("\n4. Corriger l'élan des PME")
def film(t, r, e, R):
    """Des histoires fabriquées à partir de fin 2003, avec les effets de wilaya et d'année que les données donnent pour ces valeurs."""
    u = Y[1:] - r * Y[1:] @ W.T - t * Y[:-1] - e * Y[:-1] @ W.T; c = u.mean(0) + u.mean(1, keepdims=True) - u.mean(); s = math.sqrt(((u - c) ** 2).sum() / 47 / 18); A = inv(np.eye(N) - r * W); o = []
    for _ in range(R):
        y = [Y[0]]
        for k in range(19): y.append(A @ (t * y[-1] + e * W @ y[-1] + c[k] + s * h.normal(size=N)))
        o.append(np.array(y))
    return o
trois = lambda q: np.array([q["b"][0], q["r"], q["b"][1]]); obs = trois(DY); th = obs.copy()
for _ in range(8): th = th + obs - np.mean([trois(modele(z, marges=False)) for z in film(*th, 400)], 0)
def moities(Y): c = lambda k: (trois(modele(Y[:k + 1], marges=False)) + trois(modele(Y[k:], marges=False))) / 2; return 2 * trois(modele(Y, marges=False)) - (c(9) + c(10)) / 2
def instrument(Y):
    """Anderson et Hsiao : les variations, avec le niveau d'il y a deux ans pour instrument. Rend tau et la force F de l'instrument."""
    d = np.diff(Y, axis=0); y, x, z = (v - v.mean(1, keepdims=True) for v in (d[1:], d[:-1], Y[:-2])); f = (z * x).sum() / (z * z).sum(); return float((z * y).sum() / (z * x).sum()), float(f ** 2 * (z * z).sum() / ((x - f * z) ** 2).sum() * (x.size - len(x) - 1))
JK, AH = moities(Y), instrument(Y); print(f"   direct : tau {obs[0]:.3f}, rho {obs[1]:.3f}, eta {obs[2]:.3f}\n   par simulation : tau {th[0]:.3f}, rho {th[1]:.3f}, eta {th[2]:.3f}\n   par les deux moitiés : tau {JK[0]:.3f}, rho {JK[1]:.3f}, eta {JK[2]:.3f}\n   par un instrument : tau {AH[0]:.1f}, force F = {AH[1]:.3f}")
SO = film(th[0], 0, 0, 1000); ES = np.array([(modele(z, marges=False)["b"][0], moities(z)[0], instrument(z)[0]) for z in SO]); print(f"   essai, vrai tau {th[0]:.2f}, sans écho : direct {ES[:, 0].mean():.3f} (écart-type {ES[:, 0].std():.3f}), deux moitiés {ES[:, 1].mean():.3f} ({ES[:, 1].std():.3f}), instrument : médiane {np.median(ES[:, 2]):.2f}, moitié des essais entre {np.quantile(ES[:, 2], .25):.1f} et {np.quantile(ES[:, 2], .75):.1f}")
SS = [modele(z, False, marges=False) for z in SO]; rs = np.array([q["r"] for q in SS]); print(f"   dans ces mondes SANS écho, le modèle sans élan trouve rho = {rs.mean():.2f} en moyenne, une étoile dans {100*np.mean([q['LR'] > 3.8415 for q in SS]):.0f} % ; au moins {ST['r']:.2f} dans {100*np.mean(rs >= ST['r']):.0f} % ; le modèle avec élan met une étoile dans {100*np.mean([modele(z, marges=False)['LR'] > 3.8415 for z in SO]):.0f} %")

print("\n5. La piste de l'eau (chapitre 5), avec l'élan"); PIS = {}
for n, k, pt in (("même année", 0, False), ("un an après", 1, False), ("un an après, avec pentes", 1, True)): q = PIS[n] = modele(Y[2 + k:15 + k], plus=(EAU, EAU @ W.T), pente=pt); print(f"   {n:<25} tau {q['b'][0]:.2f} ; voisines {q['b'][3]:.3f} ({q['se'][3]:.3f}), t = {q['b'][3]/q['se'][3]:.1f}")

print("\n6. Vers quel niveau chaque wilaya roule-t-elle ?"); G = {}
for n, t in (("direct", obs[0]), ("corrigé", th[0])): m = tare(Y)[-1]; u = (Y[1:] - t * Y[:-1]).mean(0); but = (u - u.mean()) / (1 - t); G[n] = but, but - m; o = np.argsort(but - m); print(f"   élan {n} ({t:.2f}) : écart-type des niveaux visés {but.std():.2f}, de ceux de 2022 {(Y[-1]-Y[-1].mean()).std():.2f}")
ACT = Y[-1] - Y[-1].mean()
for n, (but, _) in G.items(): g = but - ACT; G[n] = but, g; o = np.argsort(g); print(f"   {n} : à gagner, " + ", ".join(f"{nom[i]} {g[i]:+.2f}" for i in o[::-1][:4]) + " ; à perdre, " + ", ".join(f"{nom[i]} {g[i]:+.2f}" for i in o[:4]))
print(f"   corrélation entre les deux cartes d'écarts {np.corrcoef(G['direct'][1], G['corrigé'][1])[0, 1]:.2f}")
