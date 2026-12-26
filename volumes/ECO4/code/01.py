"""ECO4, chapitre 1 : ce que les moindres carrés font d'un SAR. NumPy seul, moins d'une minute.
   Depuis la racine du dépôt :  python volumes/ECO4/code/01.py"""
import csv, math
import numpy as np
np.set_printoptions(precision=2, suppress=True)

def limite(W, X, b, r, s2):
    """Valeur moyenne approchée des moindres carrés dans un SAR : rho, coefficients, et les trois morceaux de la formule."""
    n = len(W); A = W @ np.linalg.inv(np.eye(n) - r * W); Q = np.linalg.qr(X)[0]; M = np.eye(n) - Q @ Q.T; m = A @ X @ b
    echo, signal, bruit = s2 * np.trace(M @ A), m @ M @ m, s2 * np.sum((M @ A) ** 2); d = echo / (signal + bruit)
    return r + d, b - d * np.linalg.lstsq(X, m, rcond=None)[0], (echo, signal, bruit)

def mco(W, X, Y):
    """Moindres carrés de y sur Wy et X, une colonne de Y par carte : rho, son écart-type, puis les pentes de X."""
    Q, R = np.linalg.qr(X); V = W @ Y; e0, e1 = Y - Q @ (Q.T @ Y), V - Q @ (Q.T @ V); k = X.shape[1] + 1
    c = (e1 * e0).sum(0) / (e1 ** 2).sum(0); s2 = ((e0 - c * e1) ** 2).sum(0) / (len(X) - k)
    return c, np.sqrt(s2 / (e1 ** 2).sum(0)), np.linalg.solve(R, Q.T @ (Y - c * V)), e0, e1

G = np.round(np.arange(-.98, .9801, .002), 3)
def corrige(e0, e1, om):
    """Résout l'équation corrigée : e1'(e0 - rho e1) = (S/n) tr(WV). C'est aussi le sommet de la vraisemblance."""
    n = len(e0); a, b, c = (e0 ** 2).sum(0), (e0 * e1).sum(0), (e1 ** 2).sum(0); r, lo, hi = None, np.full(len(b), -.999), np.full(len(b), .999)
    for _ in range(50):          # dichotomie : le membre de gauche moins celui de droite change de signe une fois sur nos cartes
        r = (lo + hi) / 2; S = a - 2 * r * b + r * r * c; g = b - r * c - S / n * (om[:, None] / (1 - r * om[:, None])).sum(0); lo, hi = np.where(g > 0, r, lo), np.where(g > 0, hi, r)
    return r

print("1. Quatre villages autour d'un lac, rho = 0,5, beta = 1, sigma = 1 (exemple inventé)")
L4 = np.array([[0, .5, 0, .5], [.5, 0, .5, 0], [0, .5, 0, .5], [.5, 0, .5, 0]]); A4 = L4 @ np.linalg.inv(np.eye(4) - .5 * L4); x4 = np.array([3., 0, 0, 0]); m4 = A4 @ x4
E4, B4, S4 = np.trace(A4), np.sum(A4 ** 2), m4 @ m4 - (m4 @ x4) ** 2 / (x4 @ x4); LAC = (E4, B4, S4, .5 + E4 / B4, .5 + E4 / (S4 + B4)); d4 = E4 / (S4 + B4); b4 = 1 - d4 * (m4 @ x4) / (x4 @ x4)
print("WV :\n", A4); print(f"écho {E4:.3f} ; bruit {B4:.3f} ; signal {S4:.3f} ; sans x : {LAC[3]:.3f} ; avec x : {LAC[4]:.3f} ; pente {b4:.3f} ; total {b4 / (1 - LAC[4]):.2f} au lieu de 2")

D = "donnees/"
def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T = lire("algerie/wilayas_2008.csv"); code, nom = [t["code"] for t in T], [t["wilaya"] for t in T]; N = 48
pop, urb, ana = (np.array([float(t[k]) for t in T]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for t in lire("algerie/contiguite_48.csv"): i, j = code.index(t["code_i"]), code.index(t["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); om = np.linalg.eigvals(W).real; un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10])
def par_code(l, k): d = {t["code"]: float(t[k]) for t in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for t in lire("eau/credits_48.csv"): eau[code.index(t["code"])] += float(t["consommation_kda"])
Y = {"PME": par_code([t for t in lire("pme/pme_48.csv") if t["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}

print("\n2. L'écho de chaque wilaya, rho = 0,5")
A = W @ np.linalg.inv(np.eye(N) - .5 * W); ECHO = np.diag(A); o = np.argsort(-ECHO)
print("   moyenne", round(ECHO.mean(), 3), ";", ", ".join(f"{nom[i]} {ECHO[i]:.2f} ({int(C[i].sum())} voisines)" for i in (*o[:4], *o[-3:]))); print(f"   part du choc de la wilaya i dans la moyenne de ses voisines ; corrélation avec 1/(ses voisines) {np.corrcoef(ECHO, 1 / C.sum(1))[0, 1]:.2f}, avec la moyenne des 1/(voisines de ses voisines) {np.corrcoef(ECHO, W @ (1 / C.sum(1)))[0, 1]:.2f}")

print("\n3. Trois études sur 48 wilayas"); ETU = {}; h = np.random.default_rng(401)
for q, v in Y.items():
    y = np.log(1000 * v / pop)[:, None]; r, se, b, e0, e1 = mco(W, X, y); rc = corrige(e0, e1, om)[0]; bc = np.linalg.lstsq(X, y - rc * W @ y, rcond=None)[0][:, 0]; s2 = ((y[:, 0] - rc * W @ y[:, 0] - X @ bc) ** 2).mean()
    p, bp, mor = limite(W, X, bc, rc, s2); Z = np.linalg.solve(np.eye(N) - rc * W, (X @ bc)[:, None] + math.sqrt(s2) * h.normal(size=(N, 20000))); sim = mco(W, X, Z)[0]
    ETU[q] = dict(mco=r[0], se=se[0], ml=rc, b=b[2, 0], bc=bc[2], tot=b[2, 0] / (1 - r[0]), totc=bc[2] / (1 - rc), prevu=p, sim=sim.mean(), mor=mor, part=mor[1] / (mor[1] + mor[2]))
    e = ETU[q]; print(f"   {q:<10} rho : moindres carrés {e['mco']:.2f} ({e['se']:.2f}), corrigé {e['ml']:.2f} ; analphabétisme : pente {e['b']:.2f} et {e['bc']:.2f}, total {e['tot']:.2f} et {e['totc']:.2f} ; formule {p:.2f}, simulé {e['sim']:.2f} ; part du signal {100 * e['part']:.0f} %")

print("\n4. Plus de territoires : damier, rho = 0,5, beta = 1, sigma = 1, x au hasard, 2 000 cartes"); TAILLE = {}
def damier(c):
    I = np.arange(c * c).reshape(c, c); Q = np.zeros((c * c, c * c))
    for a, b in ((I[:, 1:], I[:, :-1]), (I[1:], I[:-1])): Q[a.ravel(), b.ravel()] = Q[b.ravel(), a.ravel()] = 1
    return Q / Q.sum(1, keepdims=True), Q.sum(1)
for c in (7, 15, 25, 39):
    U, deg = damier(c); n = c * c; w = np.linalg.eigvalsh(U * np.sqrt(deg)[:, None] / np.sqrt(deg)); K = 2000; XX = np.column_stack([np.ones(n), h.normal(size=n)]); V = np.linalg.inv(np.eye(n) - .5 * U)
    r, se, b, e0, e1 = mco(U, XX, V @ (XX[:, 1:] + h.normal(size=(n, K)))); rc = corrige(e0, e1, w); TAILLE[n] = (r.mean(), r.std(), 100 * (abs(r - .5) < 1.96 * se).mean(), limite(U, XX, np.array([0, 1.]), .5, 1.)[0], rc.mean(), rc.std())
    print(f"   {n:>5} territoires : moindres carrés {r.mean():.3f} (dispersion {r.std():.3f}), formule {TAILLE[n][3]:.3f}, intervalles justes {TAILLE[n][2]:.0f} % ; corrigé {rc.mean():.3f} ({rc.std():.3f})")

print("\n5. Plus de voisins : groupes de d + 1 territoires, tous voisins, rho = 0,5, beta = 1, sigma = 1"); VOIS = {}
def groupe(d, r=.5, t=None):
    """Limite exacte. t = None : pas de x. Sinon t est la part de x commune à tout le groupe (0 : au hasard ; 0,5 : en taches)."""
    echo, bruit = r / ((1 - r) * (d + r)), (1 / (1 - r) ** 2 + d / (d + r) ** 2) / (d + 1); s = 0
    if t is not None: e = t + (1 - t) / (d + 1); s = e * (1 - e) * (1 / (1 - r) + 1 / (d + r)) ** 2
    return r + echo / (s + bruit)
def tirage(d, t, g, K, r=.5):
    e = h.normal(size=(g, d + 1, K)); x = 0 * e[:, :, :1] if t is None else math.sqrt(t) * h.normal(size=(g, 1, 1)) + math.sqrt(1 - t) * h.normal(size=(g, d + 1, 1)); z = x + e; m = z.mean(1, keepdims=True)
    y = (z - m) / (1 + r / d) + m / (1 - r); v = ((d + 1) * y.mean(1, keepdims=True) - y) / d; F, H = (y * v).sum((0, 1)), (v * v).sum((0, 1))
    if t is not None: F, H = F - (x * y).sum((0, 1)) * (x * v).sum((0, 1)) / (x * x).sum(), H - (x * v).sum((0, 1)) ** 2 / (x * x).sum()
    return (F / H).mean()
for d in (1, 2, 5, 10, 20, 50, 100):
    g = max(300, 6000 // (d + 1)); VOIS[d] = [(groupe(d, t=t), tirage(d, t, g, 60)) for t in (None, 0, .5)]
    print(f"   {d:>3} voisins : " + " ; ".join(f"{q} {a:.3f} (simulé {b:.3f})" for q, (a, b) in zip(("sans x", "x au hasard", "x en taches"), VOIS[d])))
