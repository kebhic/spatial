"""ECO4, chapitre 9 : le banc d'essai. Six méthodes, huit mondes, les mêmes cartes pour toutes. NumPy et SciPy, environ trois minutes.
   Depuis la racine du dépôt :  python volumes/ECO4/code/09.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): c7 = runpy.run_path(str(Path(__file__).with_name("07.py")))   # données et méthodes des chapitres 5 à 7
ROB, W, X, Y, damier, c5, pop, Q2 = (c7[k] for k in ("ROB", "W", "X", "Y", "damier", "c5", "pop", "Q2")); SAR = c5["SAR"]; h = np.random.default_rng(409); N = 48

print("1. Deux méthodes, cinq essais, vraie valeur 0,5 (exemple inventé)"); A5, B5 = np.array([.4, .4, .5, .3, .4]), np.array([.2, .8, .5, .9, .1]); MAIN = {}
for t, v in (("A", A5), ("B", B5)): MAIN[t] = v.mean() - .5, v.std(), math.sqrt(((v - .5) ** 2).mean()); print(f"   {t} : biais {MAIN[t][0]:.2f}, dispersion {MAIN[t][1]:.3f}, erreur typique {MAIN[t][2]:.3f}")

METHODES = ("moindres carrés", "vraisemblance", "instruments", "moments", "moments robustes", "vraisemblance prudente")
class BANC:
    """Toutes les méthodes sur les mêmes cartes. Chacune renvoie l'estimation et son écart-type."""
    def __init__(s, W, X): s.Z = ROB(W, X).pose_quad(Q2(W)); s.P = SAR(W, np.column_stack([X, W @ X[:, 1:]]), np.eye(len(W))[:, :1]); s.trA(s.Z); s.trA(s.P)
    def trA(s, Z): om = Z.om; g = Z.G[:, None]; w = om / (1 - g * om); Z.t1, Z.t2 = w.sum(1), (w * w).sum(1); Z.t3 = np.array([np.sum((Z.W @ np.linalg.inv(Z.I - r * Z.W)) ** 2) for r in Z.G[::60]])
    def ml(s, Z, Y):
        r = np.clip(Z.ml(Y), Z.G[0], Z.G[-1]); u = Y - r * (Z.W @ Y); L = np.linalg.pinv(Z.X); mu = Z.X @ (L @ u); s2 = ((u - mu) ** 2).mean(0); i = np.clip(np.round((r - Z.G[0]) / (Z.G[-1] - Z.G[0]) * (len(Z.G) - 1)).astype(int), 0, len(Z.G) - 1); t3 = np.interp(r, Z.G[::60], Z.t3); m = np.empty_like(Y); g = np.round(r, 2)
        for v in np.unique(g): c = g == v; m[:, c] = Z.M @ (Z.W @ np.linalg.solve(Z.I - v * Z.W, mu[:, c]))
        return r, 1 / np.sqrt((m * m).sum(0) / s2 + Z.t2[i] + t3 - 2 * Z.t1[i] ** 2 / Z.n)
    def tout(s, Y):
        Z = s.Z; a, b = Z.M @ Y, Z.M @ (Z.W @ Y); r = (a * b).sum(0) / (b * b).sum(0); e = a - r * b; mc = r, np.sqrt((e * e).sum(0) / (Z.n - Z.k - 1) / (b * b).sum(0)); d = Z.dmc(Y); m = Z.gmm(Y); v = Z.rob(Y); return dict(zip(METHODES, (mc, s.ml(Z, Y), d[:2], m[:2], v[:2], s.ml(s.P, Y))))
def bilan(R, vrai): return {k: dict(med=np.median(r), biais=np.median(r) - vrai, dis=np.subtract(*np.quantile(r, [.75, .25])) / 1.349, err=np.median(abs(r - vrai)), eqm=math.sqrt(np.mean((r - vrai) ** 2)), cov=100 * (abs(r - vrai) < 1.96 * s).mean(), oui=100 * (abs(r) > 1.96 * s).mean(), r=r, s=s) for k, (r, s) in R.items()}
def mondes(W, X, b, s2, th, v, E):
    """Huit mondes faits avec les mêmes chocs E. Renvoie y et la vraie influence."""
    n = len(W); S = lambda r, u: np.linalg.solve(np.eye(n) - r * W, u); m = (X @ b)[:, None]; f = (np.column_stack([X[:, :1], .3 * X[:, 1:]]) @ b)[:, None]; e = math.sqrt(s2) * E; g = math.sqrt(s2) * np.sinh(.9 * E) / math.sqrt((math.exp(1.62) - 1) / 2); d = (W @ X[:, 1:] @ th)[:, None]
    return {"influence": (S(.5, m + e), .5), "influence, variable faible": (S(.5, f + e), .5), "influence, chocs irréguliers": (S(.5, m + g), .5), "influence, chocs inégaux": (S(.5, m + np.sqrt(v / v.mean())[:, None] * e), .5), "rien": (m + e, 0), "cause cachée (SEM)": (m + S(.5, e), 0), "effet direct (SLX)": (m + d + e, 0), "les deux (SDEM)": (m + d + S(.5, e), 0)}
e = c5["ETU"]["industrie"]; c = c7["SLX"]["industrie"][0]; TOUR = {}; CLE = {}
print("\n2. Le tournoi : 48 wilayas, modèle de l'industrie, 10 000 cartes ; puis un damier de 400 cases, 2 000 cartes")
n = 400; XX = np.column_stack([np.ones(n), h.normal(size=n)]); D = damier(20); vv = np.exp(h.normal(size=n)); CAS = {"48": (W, X, e["b"], e["s2"], c[3:], 1 / pop, 10000), "400": (D, XX, np.array([0, 1.]), 1., np.array([.5]), vv, 2000)}
for t, (V, x, b, s2, th, v, K) in CAS.items():
    Bc = BANC(V, x)
    for m, (y, vrai) in mondes(V, x, b, s2, th, v, h.normal(size=(len(V), K))).items():
        TOUR[t, m] = bilan(Bc.tout(y), vrai); print(f"   {t:>3} {m}, vraie influence {vrai}")
        q = [TOUR[t, m][k] for k in ("instruments", "vraisemblance prudente")]; CLE[t, m] = 100 * ((abs(q[0]["r"]) > 1.96 * q[0]["s"]) & (abs(q[1]["r"]) > 1.96 * q[1]["s"]) & (q[0]["r"] * q[1]["r"] > 0)).mean()
        for k, q in TOUR[t, m].items(): print(f"         {k:<23} médiane {q['med']:5.2f} ; dispersion {q['dis']:.2f} ; erreur médiane {q['err']:.3f} ; justes {q['cov']:3.0f} % ; déclare une influence {q['oui']:3.0f} %")
        print(f"         deux clés (instruments et vraisemblance prudente d'accord) : déclare une influence {CLE[t, m]:3.0f} %")

print("\n3. Combien d'essais ? Erreur d'un pourcentage de 95 % :", " ; ".join(f"{R} essais : {196*math.sqrt(.95*.05/R):.1f} points" for R in (100, 1000, 10000)))
q = TOUR["48", "influence"]; a, b = abs(q["vraisemblance"]["r"] - .5), abs(q["moments"]["r"] - .5); RANG = {}
for R in (20, 100, 500): i = h.integers(0, 10000, (20000, R)); j = h.integers(0, 10000, (20000, R)); s = np.sign(a.mean() - b.mean()); RANG[R] = 100 * (s * (a[i].mean(1) - b[i].mean(1)) <= 0).mean(), 100 * (s * (a[i].mean(1) - b[j].mean(1)) <= 0).mean(); print(f"   {R:>3} essais : mauvais classement (vraisemblance contre moments) {RANG[R][0]:.0f} % avec les mêmes cartes, {RANG[R][1]:.0f} % avec des cartes différentes")
print(f"   erreur absolue moyenne : vraisemblance {a.mean():.3f}, moments {b.mean():.3f} ; corrélation {np.corrcoef(a, b)[0, 1]:.2f}")

print("\n4. Corriger la vraisemblance par simulation, pour nos trois études"); GR = np.round(np.arange(-.9, .981, .02), 2); CAL = {}; Bc = BANC(W, X); FIX = h.normal(size=(N, 4000))
def courbes(b, s2): return np.array([np.quantile(np.clip(Bc.Z.ml(np.linalg.solve(np.eye(N) - r * W, (X @ b)[:, None] + math.sqrt(s2) * FIX)), -.999, .999), [.025, .5, .975]) for r in GR])
def lire(C, r): return tuple(float(np.interp(r, C[:, i], GR)) for i in (1, 2, 0))
for q in Y: e = c5["ETU"][q]; C = courbes(e["b"], e["s2"]); CAL[q] = C, lire(C, e["ml"]); v = CAL[q][1]; print(f"   {q:<10} vraisemblance {e['ml']:.2f}, intervalle ordinaire de {e['ml']-1.96*e['seml']:.2f} à {e['ml']+1.96*e['seml']:.2f} ; corrigée {v[0]:.2f}, de {v[1]:.2f} à {v[2]:.2f}")
print("   Contrôle, 10 000 cartes nouvelles, modèle de l'industrie :"); e = c5["ETU"]["industrie"]; CTR = {}
for r in (0, .3, .5, .7):
    y = np.linalg.solve(np.eye(N) - r * W, (X @ e["b"])[:, None] + math.sqrt(e["s2"]) * h.normal(size=(N, 10000))); p, s = Bc.ml(Bc.Z, y); o = 100 * (abs(p - r) < 1.96 * s).mean(); L = [np.array([np.interp(p, CAL[q][0][:, i], GR) for i in (1, 2, 0)]) for q in ("industrie", "PME")]; CTR[r] = np.median(p), o, np.median(L[0][0]), *(100 * ((l[1] <= r) & (r <= l[2])).mean() for l in L); print(f"      rho = {r} : ordinaire, médiane {CTR[r][0]:.2f}, justes {CTR[r][1]:.0f} % ; corrigée, médiane {CTR[r][2]:.2f}, justes {CTR[r][3]:.0f} % ; avec les courbes des PME {CTR[r][4]:.0f} %")

print("\n5. Les six méthodes sur nos trois études"); REEL = {}
for q, y in Y.items(): REEL[q] = {k: (r[0], s[0]) for k, (r, s) in Bc.tout(y[:, None]).items()}; print(f"   {q:<10} " + " ; ".join(f"{k} {r:.2f} ({s:.2f})" for k, (r, s) in REEL[q].items()))
