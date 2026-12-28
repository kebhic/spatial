"""ECO6, chapitre 3 : la rumeur. Quelle part de l'effet revient chez soi, et chez qui ? NumPy, quelques secondes.
   Depuis la racine du dépôt :  python volumes/ECO6/code/03.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(603); np.set_printoptions(precision=3, suppress=True); inv = np.linalg.inv

print("1. Trois communes A - B - C, rho = 0,5 (exemple inventé)"); W3 = np.array([[0, 1, 0], [.5, 0, .5], [0, 1, 0]]); V3 = inv(np.eye(3) - .5 * W3); W4 = np.linalg.matrix_power
print(f"   diagonale de V {np.diag(V3)} ; plafond 1/(1 - rho²) = {1/.75:.3f} ; un aller-retour (rho² W²) {np.diag(.25*W3@W3)} ; deux allers-retours {np.diag(.0625*W4(W3, 4))}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10]); XL = np.column_stack([X, W @ X[:, 1:]])
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}
I = np.eye(N); om = np.linalg.eigvals(W).real
def estime(y, m, W=W, X=X):
    """Maximum de vraisemblance. Rend rho (ou lambda), les pentes chez soi, celles des voisines, et le tableau des effets de chaque variable."""
    n, q = len(y), X.shape[1] - 1; Z = np.column_stack([X, W @ X[:, 1:]]) if m in ("SLX", "SDM") else X; J = np.eye(n)
    def L(r, tout=False): A = J - r * W; F = A @ Z if m == "SEM" else Z; b = np.linalg.lstsq(F, A @ y, rcond=None)[0]; s2 = ((A @ y - F @ b) ** 2).mean(); return (b, s2) if tout else np.linalg.slogdet(A)[1] - n / 2 * math.log(s2)
    r = 0.
    if m in ("SAR", "SEM", "SDM"):
        a, c = -.95, .95
        for _ in range(12): g = np.linspace(a, c, 21); k = int(np.argmax([L(v) for v in g])); a, c = g[max(k - 1, 0)], g[min(k + 1, 20)]
        r = (a + c) / 2
    b, s2 = L(r, True); t = b[q + 1:] if len(b) > q + 1 else np.zeros(q); V = np.linalg.inv(J - r * W) if m in ("SAR", "SDM") else J; return dict(r=r, b=b[1:q + 1], t=t, s2=s2, b0=b[0], V=V, S=[V @ (b[j + 1] * J + t[j] * W) for j in range(q)])
def trois(S): n = len(S); d = np.trace(S) / n; t = S.sum() / n; return d, t - d, t
dist = np.zeros((N, N)) + np.diag([np.inf] * N); route = dist.copy()
for q in lire("algerie/routes_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); dist[i, j] = dist[j, i] = float(q["km_vol"]); route[i, j] = route[j, i] = float(q["km_route"])
def proches(D, k):
    K = np.zeros((N, N))
    for i, o in enumerate(np.argsort(D, axis=1, kind="stable")): K[i, o[:k]] = 1
    return K
C2 = (C + C @ C > 0) * 1.; np.fill_diagonal(C2, 0); FAM = {"Contiguïté": C, "Contiguïté, ordres 1 et 2": C2, **{f"{k} plus proches": proches(dist, k) for k in (3, 4, 5, 6, 8, 10)}, "Seuil de 722 km": (dist <= 722) * 1., "Distance inverse": 1 / dist, "Distance inverse, carré": dist ** -2, "Distance inverse, cube": dist ** -3, "4 plus proches, route": proches(route, 4), "Route inverse, carré": route ** -2}
FAM = {k: B / B.sum(1, keepdims=True) for k, B in FAM.items()}
s = C.sum(1); y = Y["industrie"]; e = estime(y, "SAR"); r = e["r"]; V = e["V"]; ret = np.diag(V) - 1; haut, bas = .77, .23
print(f"\n2. Le retour chez les 48 wilayas, SAR de l'industrie, rho = {r:.3f}"); o = np.argsort(-ret); ami = (W @ (1 / s)); 
print("   le plus : " + ", ".join(f"{nom[i]} {100*ret[i]:.1f} % ({s[i]:.0f} voisines, qui en ont {(C[i]@s)/s[i]:.1f} en moyenne)" for i in o[:5]) + "\n   le moins : " + ", ".join(f"{nom[i]} {100*ret[i]:.1f} % ({s[i]:.0f}, {(C[i]@s)/s[i]:.1f})" for i in o[-5:]))
print(f"   moyenne {100*ret.mean():.1f} % ; plafond {100*(1/(1-r*r)-1):.0f} % ; corrélation du retour avec mon nombre de voisines {np.corrcoef(ret, s)[0, 1]:.2f}, avec la moyenne des 1/(nombre de voisines) de mes voisines {np.corrcoef(ret, ami)[0, 1]:.2f}")
print("   sud et bords : " + ", ".join(f"{n} {100*ret[nom.index(n)]:.1f} % ({s[nom.index(n)]:.0f})" for n in ("Tindouf", "Illizi", "Tamanrasset", "Alger", "Tizi Ouzou", "Bejaia")))

print("\n3. Par quels chemins ? Part du retour moyen selon la longueur de la boucle"); BOU = {}
for q in (r, haut, -r):
    Vq = inv(I - q * W); d = np.trace(Vq) / N - 1; b = [q ** k * np.trace(W4(W, k)) / N for k in range(2, 9)]; BOU[q] = d, b; print(f"   rho = {q:+.2f} : retour moyen {100*d:.1f} % ; " + ", ".join(f"{k} pas {100*z/d:.0f}" for k, z in zip(range(2, 9), b)) + f" (en %) ; plus petit retour {100*(np.diag(Vq).min()-1):.1f} %")
print("   valeurs de rho : " + " ; ".join(f"{q} : {100*(np.trace(inv(I-q*W))/N-1):.1f} %" for q in (.1, .23, .3, .5, .7, .77, .9, .95)) + " (retour moyen)")
tri = np.diag(C @ C @ C) / 2; print(f"   triangles de voisines : {tri.sum()/3:.0f} en tout ; wilayas sans triangle : {[nom[i] for i in np.flatnonzero(tri == 0)]}")

print("\n4. Un promeneur sur cent mille : revient-il ?"); K = 100000; CU = W.cumsum(1); PRO = {}
for n in (nom[o[0]], nom[o[-1]]):
    i = nom.index(n); pos = np.full(K, i); vit = np.ones(K, bool); rev = np.zeros(K, bool)
    while vit.any(): vit &= h.random(K) < r; q = np.flatnonzero(vit); pos[q] = np.minimum((h.random(len(q))[:, None] > CU[pos[q]]).sum(1), N - 1); a = q[pos[q] == i]; rev[a] = True; vit[a] = False
    PRO[n] = rev.mean(), 1 - 1 / V[i, i]; print(f"   {n} : revient {100*rev.mean():.2f} fois sur 100 (exact {100*PRO[n][1]:.2f}) ; 1/(1 - q) = {1/(1-rev.mean()):.3f}, V = {V[i, i]:.3f}")

print("\n5. Le retour dépend du dessin de W (rho = 0,5)"); MAT = {}
for k, w in FAM.items(): d = np.diag(inv(I - .5 * w)) - 1; MAT[k] = d.mean(), d.min(), d.max(); print(f"   {k:<27} moyen {100*d.mean():5.1f} %   de {100*d.min():.1f} ({nom[d.argmin()]}) à {100*d.max():.1f} ({nom[d.argmax()]})")

print("\n6. SAR et SDM : le retour, pour chaque étude (analphabétisme, 10 points)"); RET = {}
for q, y in Y.items():
    for m in ("SAR", "SDM"): z = estime(y, m); v = np.trace(z["V"]) / N - 1; dr = np.trace(z["S"][1]) / N; f = (z["b"][1] + z["t"][1] / z["r"]) * v; RET[q, m] = z["b"][1], z["t"][1], z["r"], dr, v, f; print(f"   {q:<10} {m} : beta {z['b'][1]:.3f}, theta {z['t'][1]:.3f}, rho {z['r']:.3f} ; direct {dr:.3f} ; retour {dr - z['b'][1]:+.3f} (formule {f:+.3f}), soit {100*(dr/z['b'][1]-1):+.0f} % de beta")
