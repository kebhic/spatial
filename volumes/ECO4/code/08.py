"""ECO4, chapitre 8 : que veut dire « une grande carte » ? NumPy, SciPy (par les chapitres 5 et 6), environ une minute.
   Depuis la racine du dépôt :  python volumes/ECO4/code/08.py"""
import contextlib, csv, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): c5 = runpy.run_path(str(Path(__file__).with_name("05.py")))   # données, vraisemblance, instruments
SAR, W, X, Y, damier = (c5[k] for k in ("SAR", "W", "X", "Y", "damier")); N = 48; h = np.random.default_rng(408); nom = c5["nom"]
class GEN(SAR):
    """Pour toute matrice W, même non symétrique : le déterminant est calculé avec les valeurs propres complexes. Réponse gardée dans ]-1 ; 1[."""
    def __init__(s, W, X): super().__init__(W, X, np.eye(len(W))[:, :1]); s.G = np.linspace(-.995, .995, 1200); s.ld = np.log(abs(1 - s.G[:, None] * np.linalg.eigvals(W))).sum(1)
    def ml(s, Y): return np.clip(super().ml(Y), -.995, .995)
def info(Z, r, b, s2): a, c, _ = Z.info(r, b, s2); return a, c

print("1. Tout le monde est voisin de tout le monde : 4 villages, y = (5, 1, 3, 3) (exemple inventé)"); y4 = np.array([5., 1, 3, 3]); T4 = (np.ones((4, 4)) - np.eye(4)) / 3; print("   Wy =", (T4 @ y4).round(3), "; écarts de y :", y4 - 3, "; écarts de Wy :", (T4 @ y4 - 3).round(3))

print("\n2. Zoomer ou marcher : moyenne d'un phénomène dont la ressemblance baisse avec la distance (exp(-d/150 km))")
def carre(cote, pas): g = np.arange(pas / 2, cote, pas); return np.array([(a, b) for a in g for b in g])
def bilan(P): d = np.sqrt(((P[:, None] - P[None]) ** 2).sum(2)); S = np.exp(-d / 150); n = len(P); v = S.sum() / n ** 2; return n, math.sqrt(v), math.sqrt((n - S.sum() / n) / (n - 1) / n), 1 / v
ZOOM = {p: bilan(carre(1000, p)) for p in (250, 125, 62.5, 31.25, 20)}; MARCHE = {c: bilan(carre(c, 250)) for c in (1000, 2000, 4000, 8000, 12500)}
for t, D in (("zoom, 1 000 km de côté, pas de", ZOOM), ("marche, pas de 250 km, côté de", MARCHE)):
    for k, (n, v, o, e) in D.items(): print(f"   {t} {k:>7} km : {n:>5} points ; vraie marge {v:.3f} ; marge annoncée {o:.3f} ; avis indépendants {e:.0f}")

print("\n3. Le même phénomène vu avec des mailles différentes : la ressemblance entre voisins change"); MAILLE = {}
for p in (250, 125, 62.5, 40):
    P = carre(1000, p); n = len(P); c = int(round(1000 / p)); d = np.sqrt(((P[:, None] - P[None]) ** 2).sum(2)); L = np.linalg.cholesky(np.exp(-d / 150) + 1e-10 * np.eye(n)); Z = GEN(damier(c), np.ones((n, 1))); r = Z.ml(L @ h.normal(size=(n, 400))); MAILLE[p] = n, np.median(r), math.exp(-p / 150); print(f"   pas {p:>5} km, {n:>4} cases : influence estimée médiane {np.median(r):.2f} (corrélation entre voisins {MAILLE[p][2]:.2f})")

print("\n4. Combien de voisins ? 48 wilayas, k plus proches chefs-lieux, modèle de l'industrie"); pts = {q["code"]: (math.radians(float(q["lon_ville"])), math.radians(float(q["lat_ville"]))) for q in csv.DictReader(open("donnees/algerie/points_48.csv", encoding="utf8"))}; lo, la = np.array([pts[q] for q in c5["code"]]).T
VOL = 2 * 6371 * np.arcsin(np.sqrt(np.clip(np.sin((la[:, None] - la) / 2) ** 2 + np.cos(la[:, None]) * np.cos(la) * np.sin((lo[:, None] - lo) / 2) ** 2, 0, 1))); rang = np.argsort(np.argsort(VOL + 0, axis=1), axis=1); e = c5["ETU"]["industrie"]; KPP = {}
for k in (1, 2, 4, 8, 16, 24, 32, 40, 46, 47):
    V = ((rang >= 1) & (rang <= k)) / k; Z = GEN(V, X); iS, iC = info(Z, .5, e["b"], e["s2"]); y = np.linalg.solve(np.eye(N) - .5 * V, (X @ e["b"])[:, None] + math.sqrt(e["s2"]) * h.normal(size=(N, 4000))); r = Z.ml(y); KPP[k] = dict(iS=iS, iC=iC, med=np.median(r), dis=np.subtract(*np.quantile(r, [.75, .25])) / 1.349, bord=100 * (abs(r) > .99).mean(), vrai=Z.ml(Y["industrie"][:, None])[0], vois=[nom[j] for j in np.flatnonzero(V[nom.index('Bejaia')])]); q = KPP[k]
    print(f"   k = {k:>2} : information du signal {iS:7.3f}, de la carte {iC:6.2f} ; marge théorique {1/math.sqrt(iS+iC):.2f} ; sur 4 000 cartes, médiane {q['med']:.2f}, dispersion {q['dis']:.2f}, au bord {q['bord']:.0f} % ; données réelles {q['vrai']:.2f}")

print("\n5. Quatre fois plus de territoires, deux fois moins d'erreur ? rho = 0,5, beta = sigma = 1"); 
def etude(V, K, r=.5, be=1.):
    n = len(V); XX = np.column_stack([np.ones(n), h.normal(size=n)]); b = np.array([0, be]); Z = GEN(V, XX); y = np.linalg.solve(np.eye(n) - r * V, (XX @ b)[:, None] + h.normal(size=(n, K))); p = Z.ml(y); iS, iC = info(Z, r, b, 1.); t = (p - r) * math.sqrt(iS + iC); u = (p - p.mean()) / p.std(); return dict(n=n, med=np.median(p), dis=p.std(), bord=100 * (abs(p) > .99).mean(), th=1 / math.sqrt(iS + iC), asy=(u ** 3).mean(), iS=iS, iC=iC, cov=100 * (abs(t) < 1.96).mean(), moy=p.mean())
def anneaux(n, k): V = np.zeros((n, n)); [V.__setitem__((np.arange(n), (np.arange(n) + s * j) % n), 1 / (2 * k)) for j in range(1, k + 1) for s in (1, -1)]; return V
def dire(t, q): print(f"   {t:<34} n = {q['n']:>4} : moyenne {q['moy']:.3f}, dispersion {q['dis']:.3f} (théorie {q['th']:.3f}), asymétrie {q['asy']:.2f}, justes {q['cov']:.0f} %, information {q['iS']:.0f} + {q['iC']:.0f}")
TAI = {}
for c, K in ((5, 8000), (10, 8000), (20, 3000), (40, 400)): TAI[c * c] = etude(damier(c), K); dire("4 voisins (damier)", TAI[c * c])
RAC = {}; TIERS = {}
for n, K in ((50, 4000), (200, 4000), (800, 1000)): RAC[n] = etude(anneaux(n, max(1, int(round(math.sqrt(n) / 2)))), K); dire(f"{2*max(1,int(round(math.sqrt(n)/2)))} voisins (racine de n)", RAC[n])
for n, K in ((50, 4000), (200, 4000), (800, 1000)): TIERS[n] = etude(anneaux(n, n // 5), K); dire(f"{2*(n//5)} voisins (40 % de la carte)", TIERS[n])

print("\n6. La capitale voisine de tous : étoile"); ETO = {}
for n, K in ((50, 4000), (200, 4000), (800, 1000)): V = np.zeros((n, n)); V[0, 1:] = 1 / (n - 1); V[1:, 0] = 1; ETO[n] = etude(V, K); dire("étoile", ETO[n]); E = h.normal(size=(n, 20000 if n < 500 else 4000)); y = np.linalg.solve(np.eye(n) - .5 * V, E); ETO[n]["var"] = y.mean(0).var(); print(f"      variance de la moyenne de y : {ETO[n]['var']:.2f} (étoile), {np.linalg.solve(np.eye(n) - .5 * anneaux(n, 2), E).mean(0).var():.3f} (4 voisins en anneau)")

print("\n7. Combien de territoires pour nos études ? (même carte, même signal, répétés)"); BES = {}
for q in Y: e = c5["ETU"][q]; s = 1 / math.sqrt(e["iS"] + e["iC"]); BES[q] = s, {m: 48 * (1.96 * s / m) ** 2 for m in (.1, .05)}, s * math.sqrt(48 / 1541); print(f"   {q:<10} écart-type {s:.2f} avec 48 ; pour une marge de 0,10 : {BES[q][1][.1]:.0f} territoires ; de 0,05 : {BES[q][1][.05]:.0f} ; avec 1 541 communes, écart-type {BES[q][2]:.3f}")
