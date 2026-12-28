"""ECO6, chapitre 1 : la photo et le film. Pourquoi beta n'est plus l'effet marginal. NumPy, quelques secondes.
   Depuis la racine du dépôt :  python volumes/ECO6/code/01.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(601); NOM = ("régression", "SLX", "SAR", "SEM", "SDM"); VAR = ("urbanisation", "analphabétisme"); np.set_printoptions(precision=3, suppress=True)

print("1. Trois communes sur une route, A - B - C ; rho = 0,5 et beta = 3 (exemple inventé)"); W3 = np.array([[0, 1, 0], [.5, 0, .5], [0, 1, 0]]); S3 = 3 * np.linalg.inv(np.eye(3) - .5 * W3); print("   tableau des effets (ligne : qui reçoit ; colonne : où x augmente)\n   " + str(S3).replace("\n", "\n   "))
x3 = np.array([0, 3, 0.]); y3 = S3 @ x3; P3 = np.polyfit(x3, y3, 1)[0]; print(f"   x = {x3} donne y = {y3} ; pente de la régression simple {P3:.2f} ; beta 3 ; effet direct moyen {np.trace(S3)/3:.2f} ; effet total {S3.sum()/3:.2f}")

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

print("\n2. Trois études, cinq modèles : le coefficient beta, puis les effets moyens (pour 10 points de plus)"); EST = {}
for q, y in Y.items():
    for j, v in enumerate(VAR):
        print(f"   {q}, {v}")
        for m in NOM: e = EST.setdefault((q, m), estime(y, m)); d, i, t = trois(e["S"][j]); print(f"      {m:<11} beta {e['b'][j]:6.2f}   theta {e['t'][j]:6.2f}   force {e['r']:5.2f}   direct {d:6.2f}   indirect {i:6.2f}   total {t:6.2f}   beta / total {e['b'][j]/t:5.2f}")

print("\n3. Une wilaya change seule : photo et film (industrie, analphabétisme, 5 points de moins)"); CAS = {}
for m in ("SAR", "SDM", "SLX"):
    e = EST["industrie", m]; S = e["S"][1]; print(f"   {m} : photo {-.5*e['b'][1]:+.3f} soit {100*(math.exp(-.5*e['b'][1])-1):+.1f} %")
    for w in ("Setif", "Djelfa", "Bejaia"): k = nom.index(w); c = -.5 * S[:, k]; o = np.argsort(-c); CAS[m, w] = c; print(f"      {w:<8} : chez elle {100*(math.exp(c[k])-1):+.1f} % ; ailleurs, somme des effets en logarithmes {c.sum()-c[k]:.3f} contre {c[k]:.3f} chez elle ; " + ", ".join(f"{nom[z]} {100*(math.exp(c[z])-1):+.1f} %" for z in o[1:5]))
c = -.5 * EST["industrie", "SAR"]["S"][1]; print(f"   SAR, si les 48 baissent ensemble : {100*(math.exp(c.sum(1)[0])-1):+.1f} % partout (étendue des sommes de lignes {np.ptp(c.sum(1)):.1e}) ; effet propre de {100*(math.exp(np.diag(c).min())-1):.1f} % ({nom[np.diag(c).argmin()]}) à {100*(math.exp(np.diag(c).max())-1):.1f} % ({nom[np.diag(c).argmax()]})")

print("\n4. Que voit la régression ordinaire quand un SAR est vrai ?"); e = EST["industrie", "SAR"]; r = e["r"]; M0 = np.linalg.pinv(X); GAMMA = (M0 @ e["V"] @ X)[1:, 1:]; bat = GAMMA @ e["b"]; b_ = EST["industrie", "régression"]["b"]
for j, v in enumerate(VAR): d, _, t = trois(e["S"][j]); print(f"   {v:<15} : beta du SAR {e['b'][j]:.2f} ; régression attendue si le SAR est vrai {bat[j]:.2f} ; régression observée {b_[j]:.2f} ; effet direct {d:.2f} ; effet total {t:.2f}")
def part(x, V): x = x - x.mean(); return x @ V @ x / (x @ x)
CORR = {}; print("   Une seule variable : pente de la régression, divisée par beta")
for rho in (.3, .5, .7):
    V = np.linalg.inv(I - rho * W); w, U = np.linalg.eigh((W + W.T) / 2); lisse = U[:, np.argsort(-np.array([part(U[:, k], W) for k in range(N)]))[0]]; mel = np.array([part(h.permutation(ana), V) for _ in range(4000)]); z = dict(direct=np.trace(V) / N, mel=mel.mean(), urb=part(urb, V), ana=part(ana, V), lisse=part(lisse, V), total=1 / (1 - rho)); CORR[rho] = z; print(f"      rho = {rho} : effet direct {z['direct']:.2f} ; analphabétisme mélangé au hasard {z['mel']:.2f} ; urbanisation {z['urb']:.2f} ; analphabétisme {z['ana']:.2f} ; variable la plus lisse {z['lisse']:.2f} ; effet total {z['total']:.2f}")
print("   ressemblance entre voisines (Moran) : " + " ; ".join(f"{k} {part(v, W):.2f}" for k, v in (("urbanisation", urb), ("analphabétisme", ana), ("la plus lisse", lisse))))

print("\n5. Quatre lectures sur 4 000 cartes simulées (SAR vrai, rho = 0,5, analphabétisme)")
K = 4000; V = np.linalg.inv(I - .5 * W); be = e["b"][1]
mu = X @ np.r_[e["b0"], e["b"]]; sg = math.sqrt(e["s2"]); YS = V @ (mu[:, None] + sg * h.normal(size=(N, K)))
G = np.linspace(-.95, .95, 191); LD = np.log(1 - np.outer(G, om)).sum(1); TR = np.array([np.trace(np.linalg.inv(I - g * W)) / N for g in G])
R = lambda U: U - X @ (M0 @ U); u, v = R(YS), R(W @ YS); L = LD[:, None] - N / 2 * np.log(((u[None] - G[:, None, None] * v[None]) ** 2).sum(1))
k = L.argmax(0); rh = G[k]; bs = (M0 @ (YS - rh * (W @ YS)))[2]; bo = (M0 @ YS)[2]
vrai = dict(beta=be, direct=be * np.trace(V) / N, total=be / .5)
LEC = {"beta, régression": bo, "beta, SAR": bs, "effet direct, SAR": bs * TR[k], "effet total, SAR": bs / (1 - rh)}
print("   vrai : " + ", ".join(f"{a} {b:.2f}" for a, b in vrai.items()) + f" ; régression attendue par la formule {((M0 @ V @ X)[1:, 1:] @ e['b'])[1]:.2f}")
for a, b in LEC.items(): print(f"   {a:<18} moyenne {b.mean():.2f}, médiane {np.median(b):.2f}, écart-type {b.std():.2f}")
