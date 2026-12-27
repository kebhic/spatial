"""ECO4, chapitre 6 : les moments généralisés dans un SAR et dans un SEM. NumPy et SciPy (loi du khi-deux), environ une minute.
   Depuis la racine du dépôt :  python volumes/ECO4/code/06.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
from scipy.stats import chi2
with contextlib.redirect_stdout(io.StringIO()): c5 = runpy.run_path(str(Path(__file__).with_name("05.py")))   # données, voisinage, vraisemblance et instruments
SAR, W, X, Y, nom, damier, L4 = (c5[k] for k in ("SAR", "W", "X", "Y", "nom", "damier", "L4")); h = np.random.default_rng(406); N = 48

class MOM(SAR):
    """Moments : lin (instruments WX et W2X) et quad (matrices P, corrigées pour que tr(MP) = 0)."""
    def quad(s, P): s.B = [s.M @ (q - np.sum(s.M * q.T) / (s.n - s.k) * s.M) @ s.M for q in P]; s.B = [(b + b.T) / 2 for b in s.B]; s.T = 2 * np.array([[np.sum(a * b) for a in s.B] for b in s.B]); return s
    def gmm(s, Y, lin=True, G=np.linspace(-.995, .995, 1991)):
        """Plusieurs tours : le poids des moments utilise la variance du tour précédent. Renvoie rho, écart-type, J, courbe."""
        a, b = s.M @ Y, s.M @ (s.W @ Y); K = Y.shape[1]; q = len(s.B); l = s.K.shape[1] if lin else 0; aa, ab, bb = (a * a).sum(0), (a * b).sum(0), (b * b).sum(0)
        A0 = np.array([(a * (B @ a)).sum(0) for B in s.B]); A1 = np.array([(a * (B @ b)).sum(0) for B in s.B]); A2 = np.array([(b * (B @ b)).sum(0) for B in s.B]); pa, pb = s.K.T @ a, s.K.T @ b; Ti = np.linalg.inv(s.T); g = G[:, None]; dl = s.n - s.k
        def crit(s2):
            f = 0
            if q: m = A0[:, None] - 2 * g * A1[:, None] + g * g * A2[:, None]; f = f + np.einsum("igk,ij,jgk->gk", m, Ti, m) / s2 ** 2
            if l: f = f + (((pa[:, None] - g * pb[:, None]) ** 2).sum(0)) / s2
            return f
        s2 = aa / dl
        for _ in range(3): f = crit(s2); i = f.argmin(0); r = G[i]; s2 = (aa - 2 * r * ab + r * r * bb) / dl
        f = crit(s2); i = np.clip(f.argmin(0), 1, len(G) - 2); c = np.arange(K); u, v, w = f[i - 1, c], f[i, c], f[i + 1, c]; r = G[i] + (G[1] - G[0]) * (u - w) / (2 * (u - 2 * v + w)); J = v - (u - w) ** 2 / (8 * (u - 2 * v + w)); D = -2 * A1 + 2 * r * A2; I = np.einsum("ik,ij,jk->k", D, Ti, D) / s2 ** 2 + ((pb ** 2).sum(0) / s2 if l else 0)
        return r, 1 / np.sqrt(I), J, f, s2
def meilleur(Z, r): return [Z.W @ np.linalg.inv(Z.I - r * Z.W)]
Q2 = lambda W: [W, W @ W]

print("1. Le lac, sans variable : y = (5, 1, 3, 3) (exemple inventé)"); y = np.array([5., 1, 3, 3]); 
for r in (0, .25, .5, .75): e = y - r * L4 @ y; print(f"   rho = {r:<5} résidus {e} ; somme des produits entre voisins {e @ L4 @ e:.2f}")
print("   racines :", np.roots([(L4 @ y) @ L4 @ (L4 @ y), -2 * y @ L4 @ (L4 @ y), y @ L4 @ y]))

print("\n2. Trois études : ce que dit la carte, ce que dit le signal"); Z = MOM(W, X).quad(Q2(W)); ETU = {}
for q, y in Y.items():
    y = y[:, None]; e = c5["ETU"][q]; A = meilleur(Z, e["ml"]); lin = e["WX et W2X"]; ca = Z.gmm(y, False); to = Z.gmm(y); Zb = MOM(W, X).quad(A); be = Zb.gmm(y); bc = Zb.gmm(y, False); d = np.array([np.sum((B + B.T) * A[0]) for B in Z.B]); part = d @ np.linalg.inv(Z.T) @ d / e["iC"]
    ecart = (lin["r"] - ca[0][0]) / math.sqrt(lin["se"] ** 2 + ca[1][0] ** 2)
    ETU[q] = dict(carte=(ca[0][0], ca[1][0]), signal=(lin["r"], lin["se"]), tout=(to[0][0], to[1][0]), J=to[2][0], pJ=chi2.sf(to[2][0], Z.q + 1), best=(be[0][0], be[1][0]), bestc=(bc[0][0], bc[1][0]), ml=(e["ml"], e["seml"]), part=part, z=ecart)
    print(f"   {q:<10} carte (W, W2) {ca[0][0]:.2f} ({ca[1][0]:.2f}) ; signal {lin['r']:.2f} ({lin['se']:.2f}) ; ensemble {to[0][0]:.2f} ({to[1][0]:.2f}), J = {to[2][0]:.1f} (p = {ETU[q]['pJ']:.3f}) ; vraisemblance {e['ml']:.2f} ({e['seml']:.2f}) ; meilleurs moments {be[0][0]:.2f} ({be[1][0]:.2f}), carte seule {bc[0][0]:.2f} ; W et W2 gardent {100*part:.0f} % de l'information de la carte ; écart carte-signal z = {ecart:.2f}")

def essai(Z, X, b, s2, r, K, th=None, loi=None, best=True):
    E = h.normal(size=(Z.n, K)) if loi is None else loi((Z.n, K)); mu = X @ b + (0 if th is None else Z.W @ X[:, 1:] @ th); y = np.linalg.solve(Z.I - r * Z.W, mu[:, None] + math.sqrt(s2) * E); o = {}; o["vraisemblance"] = (Z.ml(y), None); p = Z.dmc(y); o["signal"] = (p[0], p[1]); m = Z.gmm(y, False); o["carte"] = m[:2]; t = Z.gmm(y); o["ensemble"] = t[:2]
    if best: B = Z.B, Z.T; Z.quad(meilleur(Z, r)); t2 = Z.gmm(y); o["meilleurs"] = t2[:2]; Z.B, Z.T = B
    R = {k: dict(med=np.median(v[0]), dis=np.subtract(*np.quantile(v[0], [.75, .25])) / 1.349, rmse=np.sqrt(np.mean((v[0] - r) ** 2)), cov=None if v[1] is None else 100 * (abs(v[0] - r) < 1.96 * v[1]).mean()) for k, v in o.items()}; R["J"] = 100 * (t[2] > chi2.ppf(.95, Z.q + len(Z.B) - 1)).mean(); R["sar"] = 100 * (p[3] > chi2.ppf(.95, Z.q - 1)).mean(); R["bord"] = 100 * (abs(t[0]) > .99).mean(); return R
def dire(t, R): print(f"   {t:<24}" + " ; ".join(f"{k} {v['med']:.2f} (dispersion {v['dis']:.3f}" + ("" if v["cov"] is None else f", justes {v['cov']:.0f} %") + ")" for k, v in R.items() if isinstance(v, dict)) + f" ; J refuse {R['J']:.0f} %, Sargan {R['sar']:.0f} % ; au bord {R['bord']:.0f} %")
print("\n3. Damiers, beta = sigma = 1, rho = 0,5"); TAI = {}
for c, K in ((10, 4000), (20, 2000), (30, 1000)): n = c * c; XX = np.column_stack([np.ones(n), h.normal(size=n)]); U = MOM(damier(c), XX).quad(Q2(damier(c))); TAI[n] = essai(U, XX, np.array([0, 1.]), 1., .5, K); dire(f"{n} cases", TAI[n])
print("\n4. 48 wilayas, modèle de l'industrie, 5 000 cartes"); e = c5["ETU"]["industrie"]; S48 = {}
for f in (0, 1): S48[f] = essai(Z, X, f * e["b"], e["s2"], .5, 5000); dire(f"pentes x {f}", S48[f])

print("\n5. Trois mondes, une même question : qui dit quoi ? (0,5 = lambda ou rho ; theta = 0,5 beta)"); MONDE = {}
def monde(Z, X, b, s2, q, K):
    E = math.sqrt(s2) * h.normal(size=(Z.n, K)); xb = (X @ b)[:, None]; S = lambda v: np.linalg.solve(Z.I - .5 * Z.W, v); y = {"SAR": lambda: S(xb + E), "SEM": lambda: xb + S(E), "SLX": lambda: xb + .5 * (Z.W @ X[:, 1:] @ b[1:])[:, None] + E}[q](); p, ca, to = Z.dmc(y), Z.gmm(y, False), Z.gmm(y)
    return dict(carte=np.median(ca[0]), signal=np.median(p[0]), tout=np.median(to[0]), ml=np.median(Z.ml(y)), J=100 * (to[2] > chi2.ppf(.95, Z.q + 1)).mean(), sar=100 * (p[3] > chi2.ppf(.95, Z.q - 1)).mean())
n = 400; XX = np.column_stack([np.ones(n), h.normal(size=n)]); U4 = MOM(damier(20), XX).quad(Q2(damier(20)))
for t, z, x, b, s2, K in (("400 cases", U4, XX, np.array([0, 1.]), 1., 2000), ("48 wilayas", Z, X, e["b"], e["s2"], 5000)):
    for q in ("SAR", "SEM", "SLX"): m = MONDE[t, q] = monde(z, x, b, s2, q, K); print(f"   {t:<11} {q}  carte {m['carte']:5.2f} ; signal {m['signal']:5.2f} ; ensemble {m['tout']:5.2f} ; vraisemblance {m['ml']:5.2f} ; J refuse {m['J']:3.0f} %, Sargan {m['sar']:3.0f} %")

print("\n   Moment avec W seul, trois études : ses deux racines"); RAC = {}
for q, y in Y.items(): a, b = Z.M @ y, Z.M @ W @ y; B = Z.B[0]; RAC[q] = np.sort(np.roots([b @ B @ b, -2 * a @ B @ b, a @ B @ a]).real); E = [Z.M @ (y - v * W @ y) for v in (0, ETU[q]["carte"][0])]; RAC[q, "t"] = [u @ B @ u / math.sqrt(Z.T[0, 0]) / (u @ u / 45) for u in E]; m = np.average([ETU[q]["carte"][0], ETU[q]["signal"][0]], weights=[ETU[q][k][1] ** -2 for k in ("carte", "signal")]); RAC[q, "m"] = m; print(f"   {q:<10} {RAC[q][0]:.2f} et {RAC[q][1]:.2f} ; ressemblance des résidus voisins, en écarts-types : {RAC[q, 't'][0]:.1f} pour rho = 0, {RAC[q, 't'][1]:.1f} pour rho = {ETU[q]['carte'][0]:.2f} ; moyenne pondérée des deux témoins {m:.2f}")

print("\n6. Le J observé est-il rare ? 20 000 cartes du SAR estimé"); RARE = {}
for q in Y: e = c5["ETU"][q]; y = np.linalg.solve(Z.I - e["ml"] * W, (X @ e["b"])[:, None] + math.sqrt(e["s2"]) * h.normal(size=(N, 20000))); RARE[q] = 100 * (Z.gmm(y)[2] >= ETU[q]["J"]).mean(); print(f"   {q:<10} J = {ETU[q]['J']:.1f} : aussi grand dans {RARE[q]:.1f} % des cartes")

print("\n7. Le SEM : lambda par les trois moments de Kelejian et Prucha (1999)"); SEM = {}; L = np.linspace(-.99, .99, 39601)
def kp(W, u):
    n = len(u); a, b = W @ u, W @ W @ u; t = np.sum(W * W); m = np.array([u @ u, a @ a, u @ a]) / n; G = np.array([[2 * u @ a, -a @ a], [2 * a @ b, -b @ b], [u @ b + a @ a, -a @ b]]) / n; c = np.array([1, t / n, 0]); R = m[:, None] - G @ np.array([L, L * L]); s2 = c @ R / (c @ c); f = ((R - c[:, None] * s2) ** 2).sum(0); i = f.argmin(); return L[i], s2[i]
def sem(W, X, y): l, _ = kp(W, y - X @ np.linalg.lstsq(X, y, rcond=None)[0]); F = np.eye(len(y)) - l * W; return l, np.linalg.lstsq(F @ X, F @ y, rcond=None)[0]
for q, y in Y.items(): l, b = SEM[q] = sem(W, X, y); print(f"   {q:<10} lambda {l:.2f} ; pentes {b[1]:.3f} et {b[2]:.3f}")
