"""ECO4, chapitre 3 : calculer le log-déterminant. NumPy et SciPy, environ une minute.
   Depuis la racine du dépôt :  python volumes/ECO4/code/03.py"""
import csv, json, math
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

def carreaux(cote):
    """Découpe l'Algérie (limites des 48 wilayas) en carreaux de `cote` km. Projection équivalente. Renvoie la carte et C, 1 si un côté est commun."""
    G = json.load(open("donnees/algerie/wilayas_48.geojson", encoding="utf8"))["features"]; R = 6371.0; anneaux = []
    for i, f in enumerate(G):
        g = f["geometry"]
        for p in ([g["coordinates"]] if g["type"] == "Polygon" else g["coordinates"]): a = np.radians(np.array(p[0])); anneaux.append((i, R * (a[:, 0] - math.radians(2.5)) * np.cos(a[:, 1]), R * a[:, 1]))
    x0, x1 = min(x.min() for _, x, _ in anneaux), max(x.max() for _, x, _ in anneaux); y0, y1 = min(y.min() for _, _, y in anneaux), max(y.max() for _, _, y in anneaux); nx, ny = int((x1 - x0) / cote) + 2, int((y1 - y0) / cote) + 2; Q = -np.ones((ny, nx), int); xc = x0 + (np.arange(nx) + .5) * cote
    for i, x, y in anneaux:
        u, v = np.roll(x, -1), np.roll(y, -1)
        for l in range(max(0, int((y.min() - y0) / cote) - 1), min(ny, int((y.max() - y0) / cote) + 2)):
            h = y0 + (l + .5) * cote; k = (y > h) != (v > h); c = np.sort(x[k] + (h - y[k]) * (u[k] - x[k]) / (v[k] - y[k]))
            for a, b in zip(c[::2], c[1::2]): Q[l, (xc >= a) & (xc < b)] = i
    while True:          # on retire les carreaux sans voisin
        m = Q >= 0; n = np.zeros_like(Q); n[1:] += m[:-1]; n[:-1] += m[1:]; n[:, 1:] += m[:, :-1]; n[:, :-1] += m[:, 1:]; s = m & (n == 0)
        if not s.any(): break
        Q[s] = -1
    J = -np.ones_like(Q); J[m] = np.arange(m.sum()); e = [(a[(a >= 0) & (b >= 0)], b[(a >= 0) & (b >= 0)]) for a, b in ((J[1:], J[:-1]), (J[:, 1:], J[:, :-1]))]; i, j = (np.concatenate(q) for q in zip(*e)); C = sp.coo_matrix((np.ones(len(i)), (i, j)), (m.sum(),) * 2); return Q, (C + C.T).tocsr()

class Carte:
    """Quatre façons de calculer ln dét(I - rho W), avec W = D^-1 C."""
    def __init__(s, C): s.C = sp.csr_matrix(C); s.d = np.asarray(s.C.sum(1)).ravel(); s.n = len(s.d); s.W = sp.diags(1 / s.d) @ s.C
    def propres(s): r = 1 / np.sqrt(s.d); return np.linalg.eigvalsh((sp.diags(r) @ s.C @ sp.diags(r)).toarray())
    def lu(s, r): return np.log(splu((sp.diags(s.d) - r * s.C).tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0, options=dict(SymmetricMode=True)).U.diagonal()).sum() - np.log(s.d).sum()
    def traces(s, m=8):
        """tr(W^k) exactes, k = 1 à m : la moitié du chemin à l'aller, l'autre au retour."""
        P = {1: s.W}; t = [0.]
        for k in range(2, m + 1):
            a, b = k // 2, k - k // 2
            if b not in P: P[b] = P[b - 1] @ s.W
            t.append(P[a].multiply(P[b].T).sum())
        return np.array(t)
    def hasard(s, h, tirages=30, m=60):
        """tr(W^k) estimées avec des vecteurs tirés au hasard (Barry et Pace, 1999). Une ligne par tirage."""
        z = h.choice([-1., 1.], size=(s.n, tirages)); v = z; T = []
        for _ in range(m): v = s.W @ v; T.append((z * v).sum(0))
        T = np.array(T).T; T[:, 0] = 0; T[:, 1] = s.traces(2)[1]; return T
def serie(r, t): k = np.arange(1, np.shape(t)[-1] + 1); return -(t * r ** k / k).sum(-1)
def cheb2(r, n, t2):
    """Approximation quadratique de Chebyshev (Pace et LeSage, 2004) : elle ne demande que tr(W^2)."""
    q = 3; x = np.cos(np.pi * (np.arange(1, q + 1) - .5) / q); f = np.log(1 - r * x); c = [2 / q * (f * np.cos(np.pi * j * (np.arange(1, q + 1) - .5) / q)).sum() for j in range(q)]; return n * c[0] / 2 + c[2] * (2 * t2 - n)
def prix(r, m=2000): a = np.cos(np.pi * (np.arange(m) + .5) / m); return sum(np.log(1 - r * (u + a) / 2).mean() for u in a) / m

print("1. Le lac de quatre villages, rho = 0,5 (exemple inventé)")
L4 = Carte([[0, 1, 0, 1], [1, 0, 1, 0], [0, 1, 0, 1], [1, 0, 1, 0]]); t4 = L4.traces(8); LAC = [serie(.5, t4[:k]) for k in (2, 4, 6, 8)]; print("   tr(W^k), k = 1 à 8 :", t4.round(3), "; série arrêtée à 2, 4, 6, 8 :", np.round(LAC, 4), f"; exact {math.log(.75):.4f}")

T = list(csv.DictReader(open("donnees/algerie/wilayas_2008.csv", encoding="utf8"))); code, nom = [q["code"] for q in T], [q["wilaya"] for q in T]; C48 = np.zeros((48, 48))
for q in csv.DictReader(open("donnees/algerie/contiguite_48.csv", encoding="utf8")): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C48[i, j] = C48[j, i] = 1
W48 = Carte(C48); om = W48.propres(); h = np.random.default_rng(403); t48 = W48.traces(20); H48 = W48.hasard(h)
print("\n2. 48 wilayas : cinq méthodes"); P48 = {}
for r in (.2, .5, .8, .95):
    x = H48; q = P48[r] = dict(exact=np.log(1 - r * om).sum(), lu=W48.lu(r), s4=serie(r, t48[:4]), s20=serie(r, t48), ch=cheb2(r, 48, t48[1]), mc=serie(r, x).mean(), se=serie(r, x).std(ddof=1) / math.sqrt(30)); print(f"   rho {r:.2f} : valeurs propres {q['exact']:8.3f} ; factorisation {q['lu']:8.3f} ; série 4 termes {q['s4']:8.3f}, 20 termes {q['s20']:8.3f} ; Chebyshev 2 {q['ch']:8.3f} ; hasard {q['mc']:8.3f} (± {q['se']:.3f})")
# Le partage du log-déterminant entre les wilayas : la diagonale du logarithme de la matrice
w, U = np.linalg.eig(W48.W.toarray()); w, U = w.real, U.real; Ui = np.linalg.inv(U); PART = {r: -((U * np.log(1 - r * w)) * Ui.T).sum(1) for r in (.5, .9)}; o = np.argsort(-PART[.9])
print("   part de chaque wilaya, rho = 0,9 :", ", ".join(f"{nom[i]} {PART[.9][i]:.2f}" for i in (*o[:4], *o[-3:])), f"; somme {PART[.9].sum():.2f} ; première boucle seule, corrélation {np.corrcoef(PART[.9], np.diag(W48.W.toarray() @ W48.W.toarray()))[0, 1]:.2f}")

print("\n3. L'Algérie en carreaux"); CAR = {}
for c in (100, 50, 20, 10):
    Q, C = carreaux(c); Z = Carte(C); CAR[c] = dict(n=Z.n, Q=Q, Z=Z, **{str(r): Z.lu(r) for r in (.5, .9)}); q = CAR[c]; q["vp"] = np.log(1 - .9 * Z.propres()).sum() if Z.n < 3000 else None; q["dét"] = float(np.linalg.det(np.eye(Z.n) - .9 * Z.W.toarray())) if Z.n < 8000 else None
    print(f"   carreaux de {c:>3} km : {Z.n:>6} territoires, surface {Z.n*c*c/1e6:.2f} millions de km2 ; ln dét par territoire {q['0.5']/Z.n:.4f} (rho 0,5), {q['0.9']/Z.n:.4f} (rho 0,9) ; valeurs propres {'' if q['vp'] is None else format(q['vp'], '.3f')} contre {q['0.9']:.3f} ; dét calculé directement : {q['dét']}")
PRIX = {r: prix(r) for r in (.5, .9)}; print(f"   damier sans bord : {PRIX[.5]:.4f} et {PRIX[.9]:.4f}")

print("\n4. L'erreur du hasard diminue avec la taille : 30 tirages, 60 termes, rho = 0,9"); HAS = {}
for c in (100, 50, 20, 10): Z = CAR[c]["Z"]; x = serie(.9, Z.hasard(h, 200)); HAS[c] = (Z.n, x.std(ddof=1) / math.sqrt(30), 100 * x.std(ddof=1) / math.sqrt(30) / abs(CAR[c]["0.9"]), CAR[c]["0.9"], x.mean()); print(f"   {Z.n:>6} territoires : marge {HAS[c][1]:.3f}, soit {HAS[c][2]:.3f} % ; moyenne de 200 tirages {x.mean():.2f}, exact {CAR[c]['0.9']:.2f}")

print("\n5. Conséquence sur rho : carreaux de 10 km, beta = 1, sigma = 1, une carte simulée par valeur"); EFF = {}; Z = CAR[10]["Z"]; g = np.linspace(-.5, .99, 60); LU = np.array([Z.lu(r) for r in g]); tr = Z.traces(8); H = Z.hasard(h)
from scipy.interpolate import CubicSpline
FN = {"exact": CubicSpline(g, LU), "sans déterminant": lambda r: 0 * r, "série, 2 termes": lambda r: serie(np.asarray(r)[:, None], tr[:2]), "série, 8 termes": lambda r: serie(np.asarray(r)[:, None], tr), "Chebyshev 2": lambda r: np.array([cheb2(v, Z.n, tr[1]) for v in r]), "hasard, 30 tirages": lambda r: serie(np.asarray(r)[:, None], H.mean(0))}
for r in (.3, .6, .9):
    X = np.column_stack([np.ones(Z.n), h.normal(size=Z.n)]); y = splu((sp.identity(Z.n) - r * Z.W).tocsc()).solve(X[:, 1] + h.normal(size=Z.n)); Wy = Z.W @ y; Qx = np.linalg.qr(X)[0]; a, b = y - Qx @ (Qx.T @ y), Wy - Qx @ (Qx.T @ Wy); v = np.arange(-.4, .9899, .0001); S = np.log(a @ a - 2 * v * (a @ b) + v * v * (b @ b)); EFF[r] = {}
    for q, f in FN.items(): L = f(v) - Z.n / 2 * S; i = L.argmax(); EFF[r][q] = v[i]; se = 1 / math.sqrt(-(L[i + 50] - 2 * L[i] + L[i - 50]) / .005 ** 2) if q == "exact" else se
    EFF[r]["se"] = se; print(f"   rho {r:.1f} : écart-type {se:.4f} ; " + " ; ".join(f"{q} {EFF[r][q]:.4f}" for q in FN))

print("\n6. La même erreur sur 48 wilayas : emploi industriel, urbanisation et analphabétisme"); d = {q["code"]: float(q["emploi"]) for q in csv.DictReader(open("donnees/pme/industrie_2014.csv", encoding="utf8"))}; y = np.log([1000 * d[q["code"]] / float(q["population"]) for q in T]); X = np.column_stack([np.ones(48)] + [[float(q[k]) / 10 for q in T] for k in ("urbanisation", "analphabetisme")])
Qx = np.linalg.qr(X)[0]; Wy = W48.W @ y; a, b = y - Qx @ (Qx.T @ y), Wy - Qx @ (Qx.T @ Wy); S = np.log(a @ a - 2 * v * (a @ b) + v * v * (b @ b)); IND = {}
for q, f in {"exact": lambda r: np.log(1 - r[:, None] * om).sum(1), "série, 2 termes": lambda r: serie(r[:, None], t48[:2]), "série, 8 termes": lambda r: serie(r[:, None], t48[:8]), "Chebyshev 2": lambda r: np.array([cheb2(u, 48, t48[1]) for u in r]), "hasard, 30 tirages": lambda r: serie(r[:, None], H48.mean(0))}.items(): IND[q] = v[(f(v) - 24 * S).argmax()]
print("   " + " ; ".join(f"{q} {z:.3f}" for q, z in IND.items()))
I = np.arange(10000).reshape(100, 100); e = np.r_[np.c_[I[1:].ravel(), I[:-1].ravel()], np.c_[I[:, 1:].ravel(), I[:, :-1].ravel()]]; G100 = sp.coo_matrix((np.ones(len(e)), e.T), (10000, 10000)); GR = Carte(G100 + G100.T).lu(.9); print(f"   damier de 100 sur 100, rho = 0,9 : {GR:.3f}")
