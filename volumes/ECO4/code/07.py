"""ECO4, chapitre 7 : des chocs de tailles inégales, et des erreurs qui se ressemblent. NumPy et SciPy, une à deux minutes.
   Depuis la racine du dépôt :  python volumes/ECO4/code/07.py"""
import contextlib, csv, io, math, runpy
from pathlib import Path
import numpy as np
from scipy.stats import chi2
with contextlib.redirect_stdout(io.StringIO()): c6 = runpy.run_path(str(Path(__file__).with_name("06.py")))   # données, vraisemblance, instruments, moments
MOM, W, X, Y, damier, c5 = (c6[k] for k in ("MOM", "W", "X", "Y", "damier", "c5")); nom, pop, C = c5["nom"], c5["pop"], c5["C"]; h = np.random.default_rng(407); N = 48

class ROB(MOM):
    """Moments à diagonale nulle : ils résistent à des variances inégales. Poids et marges calculés avec les carrés des résidus."""
    def pose_quad(s, P):
        MM = np.linalg.inv(s.M * s.M); s.B0 = []
        for q in P: q = s.M @ q @ s.M; q = (q + q.T) / 2; s.B0.append(q - s.M @ ((MM @ np.diag(q))[:, None] * s.M))   # on retire D pour que diag(M(P - D)M) = 0
        s.C0 = [[a * b for a in s.B0] for b in s.B0]; s.m0 = np.diag(s.M); s.quad(P); return s
    def rob(s, Y, tours=2, G=np.linspace(-.99, .99, 397)):
        a, b = s.M @ Y, s.M @ (s.W @ Y); n, R = Y.shape; q, l = len(s.B0), s.q; g = G[:, None]; A = [np.array([(u * (B @ v)).sum(0) for B in s.B0]) for u, v in ((a, a), (a, b), (b, b))]; pa, pb = s.K.T @ a, s.K.T @ b; r = np.full(R, np.nan)
        def poids(e2): Oq = np.array([[2 * (e2 * (c @ e2)).sum(0) for c in L] for L in s.C0]).transpose(2, 0, 1); Ol = np.einsum("ia,ir,ib->rab", s.K, e2, s.K); return np.linalg.inv(Oq), np.linalg.inv(Ol)
        def crit(r, Oq, Ol, avec=None): m = A[0] - 2 * r * A[1] + r * r * A[2]; z = pa - r * pb; return np.einsum("ir,rij,jr->r", m, Oq, m) + np.einsum("ir,rij,jr->r", z, Ol, z)
        r = s.gmm(Y)[0]
        for _ in range(tours):
            Oq, Ol = poids((a - r * b) ** 2 / s.m0[:, None]); J = np.array([crit(v, Oq, Ol) for v in G]); i = np.clip(J.argmin(0), 1, len(G) - 2); c = np.arange(R); u, v, w = J[i - 1, c], J[i, c], J[i + 1, c]; r = G[i] + (G[1] - G[0]) * (u - w) / (2 * (u - 2 * v + w))
        D = -2 * A[1] + 2 * r * A[2]; I = np.einsum("ir,rij,jr->r", D, Oq, D) + np.einsum("ir,rij,jr->r", pb, Ol, pb); return r, 1 / np.sqrt(I), crit(r, Oq, Ol)
Q2 = lambda W: [W, W @ W]; echos = lambda W, r: np.diag(W @ np.linalg.inv(np.eye(len(W)) - r * W))

print("1. La route A - B - C, rho = 0,5 (exemple inventé)"); L3 = np.array([[0, 1, 0], [.5, 0, .5], [0, 1, 0]]); a = echos(L3, .5); print("   échos :", a.round(3), "; écarts à la moyenne :", (a - a.mean()).round(3))
for s2 in ((1, 1, 1), (1, 4, 1), (4, 1, 4)): print(f"   variances {s2} : moyenne du score {np.array(s2) @ (a - a.mean()):.2f}")

print("\n2. Les chocs sont-ils plus grands dans les petites wilayas ? (test de Koenker)"); Z = ROB(W, X).pose_quad(Q2(W)); lp = np.log(pop); ETU = {}
for q, y in Y.items():
    r = c5["ETU"][q]["ml"]; e = Z.M @ (y - r * W @ y); u = e * e / (e @ e / N); k = np.corrcoef(u, lp)[0, 1]; a = echos(W, r); petit = lp < np.median(lp); v = Z.rob(y[:, None], 40); ETU[q] = dict(lm=N * k * k, p=chi2.sf(N * k * k, 1), rap=u[petit].mean() / u[~petit].mean(), ce=np.corrcoef(a, u)[0, 1], rob=(v[0][0], v[1][0]), J=v[2][0], pJ=chi2.sf(v[2][0], Z.q + 1), gmm=c6["ETU"][q]["tout"], ml=c6["ETU"][q]["ml"], u=u, lien=N * np.mean((a - a.mean()) * u)); t = ETU[q]
    print(f"   {q:<10} LM = {t['lm']:.1f} (p = {t['p']:.3f}) ; variance des 24 petites / 24 grandes = {t['rap']:.1f} ; corrélation écho-variance {t['ce']:.2f} ; vraisemblance {t['ml'][0]:.2f} ({t['ml'][1]:.2f}) ; moments {t['gmm'][0]:.2f} ({t['gmm'][1]:.2f}) ; moments robustes {t['rob'][0]:.2f} ({t['rob'][1]:.2f}), J = {t['J']:.1f} (p = {t['pJ']:.3f})")

def essai(Z, mu, s2, r, K):
    y = np.linalg.solve(Z.I - r * Z.W, mu[:, None] + np.sqrt(s2)[:, None] * h.normal(size=(Z.n, K))); ml = Z.ml(y); p = Z.dmc(y); m = Z.gmm(y); v = Z.rob(y); f = lambda x, s: (np.median(x), np.subtract(*np.quantile(x, [.75, .25])) / 1.349, 100 * (abs(x - r) < 1.96 * s).mean())
    e = Z.M @ (y - ml * (Z.W @ y)); sv = (e ** 2).mean(0); A = Z.W @ np.linalg.inv(Z.I - r * Z.W); m0 = Z.M @ A @ mu; se = 1 / np.sqrt(m0 @ m0 / sv + np.sum(A * A.T) + np.sum(A * A) - 2 * np.trace(A) ** 2 / Z.n); return dict(ml=f(ml, se), signal=f(p[0], p[1]), gmm=f(m[0], m[1]), rob=f(v[0], v[1]))
def dire(t, R): print(f"   {t:<34}" + " ; ".join(f"{k} {v[0]:.2f} (dispersion {v[1]:.2f}, justes {v[2]:.0f} %)" for k, v in R.items()))
print("\n3. 48 wilayas, modèle de l'industrie, rho = 0,5"); e = c5["ETU"]["industrie"]; a = echos(W, .5); S48 = {}; mu = X @ e["b"]
VAR = {"égales": np.ones(N), "petites wilayas agitées": 1 / pop, "fort écho agité": np.exp(1.2 * (a - a.mean()) / a.std()), "fort écho calme": np.exp(-1.2 * (a - a.mean()) / a.std())}
for t, v in VAR.items(): v = v / v.mean() * e["s2"]; S48[t] = essai(Z, mu, v, .5, 4000); S48[t]["cor"] = 0. if t == "égales" else np.corrcoef(a, v)[0, 1]; S48[t]["ratio"] = v.max() / v.min(); print(f"   (corrélation écho-variance {S48[t]['cor']:.2f}, rapport max/min {S48[t]['ratio']:.0f})"); dire(t, {k: S48[t][k] for k in ("ml", "signal", "gmm", "rob")})

print("\n4. 100 villes en damier, 4 villages autour de chacune : 500 territoires"); D = damier(10) > 0; n = 500; V = np.zeros((n, n)); V[:100, :100] = D
for i in range(100):
    for j in range(4): V[i, 100 + 4 * i + j] = V[100 + 4 * i + j, i] = 1
V = V / V.sum(1, keepdims=True); XV = np.column_stack([np.ones(n), h.normal(size=n)]); T = ROB(V, XV).pose_quad(Q2(V)); a = echos(V, .5); print(f"   échos : ville {a[:100].mean():.2f}, village {a[100:].mean():.2f}"); VIL = {"e": (a[:100].mean(), a[100:].mean())}; ville = np.arange(n) < 100
for be in (1, .3):
    print(f"   beta = {be}")
    for t, (x1, x2) in (("mêmes variances", (1, 1)), ("villages 4 fois plus agités", (1, 4)), ("villes 4 fois plus agitées", (4, 1))): v = np.where(ville, x1, x2).astype(float); v /= v.mean(); q = VIL[be, t] = essai(T, be * XV[:, 1], v, .5, 2000); q["score"] = v @ (a - a.mean()); print(f"   (moyenne du score {q['score']:.1f})"); dire(t, {k: q[k] for k in ("ml", "signal", "gmm", "rob")})

print("\n5. Le refus des PME au chapitre 6 tient-il si les petites wilayas sont plus agitées ? 20 000 cartes du SAR estimé"); e = c5["ETU"]["PME"]; u = ETU["PME"]["u"]; pente = np.polyfit(lp, u, 1); v = np.clip(np.polyval(pente, lp), .1, None); v /= v.mean(); JJ = c6["ETU"]["PME"]["J"]; REF = {}
for t, w in (("égales", np.ones(N)), ("selon la population", v)): y = np.linalg.solve(np.eye(N) - e["ml"] * W, (X @ e["b"])[:, None] + np.sqrt(w * e["s2"])[:, None] * h.normal(size=(N, 20000))); REF[t] = 100 * (Z.gmm(y)[2] >= JJ).mean(), 100 * (Z.rob(y[:, :5000])[2] >= ETU["PME"]["J"]).mean(); print(f"   variances {t:<20} J >= {JJ:.1f} dans {REF[t][0]:.1f} % des cartes ; J robuste >= {ETU['PME']['J']:.1f} dans {REF[t][1]:.1f} %")

print("\n6. Quatre avis, dont deux copies (exemple inventé) : y = (6, 6, 2, 2)"); y4 = np.array([6., 6, 2, 2]); e4 = y4 - y4.mean(); K4 = np.kron(np.eye(2), np.ones((2, 2))); QUA = [math.sqrt(e4 @ e4 / 3 / 4), math.sqrt((e4 * e4).sum()) / 4, math.sqrt(e4 @ K4 @ e4) / 4]; print(f"   écart-type de la moyenne : ordinaire {QUA[0]:.2f}, White {QUA[1]:.2f}, avec les copies {QUA[2]:.2f}")

def marges(X, Ks):
    """Renvoie, pour chaque règle, une fonction qui donne les écarts-types de toutes les pentes. Ks : noyaux de Conley."""
    A = np.linalg.inv(X.T @ X); L = A @ X.T; m = 1 - (X @ A * X).sum(1); n, k = X.shape; o = {"ordinaire": lambda E: np.sqrt(np.diag(A)[:, None] * (E * E).sum(0) / (n - k)), "White": lambda E: np.sqrt((L * L) @ (E * E / m[:, None]))}
    for t, K in Ks.items(): o[t] = (lambda K: lambda E: np.sqrt(np.maximum(np.array([(l[:, None] * E * (K @ (l[:, None] * E))).sum(0) for l in L]), 0)))(K)
    return L, o
print("\n7. Des erreurs qui se ressemblent (SEM, lambda = 0,5 et x qui forme aussi des taches) : intervalles justes à 95 %"); HAC = {}
for c, K in ((7, 4000), (20, 2000), (50, 500)):
    n = c * c; D = damier(c); S = np.linalg.inv(np.eye(n) - .5 * D); P = np.array([(i, j) for i in range(c) for j in range(c)], float); d = np.sqrt(((P[:, None] - P[None]) ** 2).sum(2)); Ks = {f"Conley {p}": np.clip(1 - d / p, 0, None) for p in (2, 4, 8, 16) if p <= c}; tot = {}
    for _ in range(10): x = S @ h.normal(size=n); XX = np.column_stack([np.ones(n), x]); L, o = marges(XX, Ks); y = x[:, None] + S @ h.normal(size=(n, K // 10)); b = L @ y; E = y - XX @ b; [tot.setdefault(t, []).append((abs(b[1] - 1) < 1.96 * f(E)[1]).mean()) for t, f in o.items()]
    HAC[n] = {t: 100 * np.mean(v) for t, v in tot.items()}; print(f"   {n:>5} cases : " + " ; ".join(f"{t} {v:.0f} %" for t, v in HAC[n].items()))

print("\n8. Le SLX des trois études : trois marges"); pts = {q["code"]: (math.radians(float(q["lon_ville"])), math.radians(float(q["lat_ville"]))) for q in csv.DictReader(open("donnees/algerie/points_48.csv", encoding="utf8"))}; lo, la = np.array([pts[q] for q in c5["code"]]).T
VOL = 2 * 6371 * np.arcsin(np.sqrt(np.clip(np.sin((la[:, None] - la) / 2) ** 2 + np.cos(la[:, None]) * np.cos(la) * np.sin((lo[:, None] - lo) / 2) ** 2, 0, 1))); XL = np.column_stack([X, W @ X[:, 1:]]); L, o = marges(XL, {f"Conley {p} km": np.clip(1 - VOL / p, 0, None) for p in (150, 300, 600)}); SLX = {}; COU = {}
for q in Y:
    y = Y[q][:, None]; b = L @ y; E = y - XL @ b; SLX[q] = b[:, 0], {t: f(E)[:, 0] for t, f in o.items()}; l = c6["kp"](W, E[:, 0])[0]; w = np.clip(np.polyval(np.polyfit(lp, E[:, 0] ** 2, 1), lp), .1 * E.var(), None); print(f"   {q:<10} pentes : analphabétisme {b[2,0]:.2f}, des voisines {b[4,0]:.2f} ; lambda des résidus {l:.2f}")
    for t, s_ in SLX[q][1].items(): print(f"              {t:<14} {s_[2]:.2f} et {s_[4]:.2f} ; t = {b[2,0]/s_[2]:.1f} et {b[4,0]/s_[4]:.1f}")
    y = XL @ b + np.linalg.solve(np.eye(N) - l * W, np.sqrt(w)[:, None] * h.normal(size=(N, 20000))); bb = L @ y; EE = y - XL @ bb; COU[q] = {t: 100 * (abs(bb - b) < 1.96 * f(EE)).mean(1)[[2, 4]] for t, f in o.items()}; COU[q, "vrai"] = bb.std(1)[[2, 4]]; print("              intervalles justes si ce monde est vrai : " + " ; ".join(f"{t} {v[0]:.0f} et {v[1]:.0f} %" for t, v in COU[q].items()) + f" ; vraie dispersion {COU[q, 'vrai'][0]:.2f} et {COU[q, 'vrai'][1]:.2f}")
print("\n9. Une portée trop grande fait disparaître la marge : analphabétisme des voisines, PME"); y = Y["PME"][:, None]; E = y - XL @ (L @ y); GR = {}
for p in (150, 300, 600, 1000, 1500, 3000, 10000): K = np.clip(1 - VOL / p, 0, None); u = L[4] * E[:, 0]; GR[p] = math.sqrt(max(u @ K @ u, 0)); print(f"   portée {p:>5} km : {GR[p]:.3f}")
GR["max"] = VOL.max(); GR["med"] = np.median(VOL[np.triu_indices(N, 1)]); print(f"   distance la plus grande {GR['max']:.0f} km, médiane {GR['med']:.0f} km ; si tous les poids valent 1 : {abs(u.sum()):.1e}")
