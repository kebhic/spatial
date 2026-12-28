"""ECO6, chapitre 4 : les cadeaux. Résumer 2 304 effets par trois nombres, et voir ce que l'on perd. NumPy, quelques secondes.
   Depuis la racine du dépôt :  python volumes/ECO6/code/04.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(604); np.set_printoptions(precision=3, suppress=True); inv = np.linalg.inv

print("1. Trois communes A - B - C, rho = 0,5, beta = 6 (exemple inventé)"); W3 = np.array([[0, 1, 0], [.5, 0, .5], [0, 1, 0]]); S3 = 6 * inv(np.eye(3) - .5 * W3)
print("   S =\n  ", str(S3.round(9)).replace("\n", "\n   ")); d3 = np.diag(S3); print(f"   garde {d3} ; reçoit {S3.sum(1)-d3} ; envoie {S3.sum(0)-d3} ; moyennes : direct {d3.mean():.2f}, indirect {(S3.sum()-d3.sum())/3:.2f}, total {S3.sum()/3:.2f}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom = [q["code"] for q in T0], [q["wilaya"] for q in T0]; N = 48; pop, urb, ana = (np.array([float(q[k]) for q in T0]) for k in ("population", "urbanisation", "analphabetisme")); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); un = np.ones(N); X = np.column_stack([un, urb / 10, ana / 10]); XL = np.column_stack([X, W @ X[:, 1:]])
def par_code(l, k): d = {q["code"]: float(q[k]) for q in l}; return np.array([d[c] for c in code])
eau = np.zeros(N)
for q in lire("eau/credits_48.csv"): eau[code.index(q["code"])] += float(q["consommation_kda"])
Y = {"PME": par_code([q for q in lire("pme/pme_48.csv") if q["periode"] == "2022-12"], "pme"), "industrie": par_code(lire("pme/industrie_2014.csv"), "emploi"), "eau": eau}; Y = {k: np.log(1000 * v / pop) for k, v in Y.items()}
I = np.eye(N); 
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
s = C.sum(1); hors = ~np.eye(N, dtype=bool); emploi = par_code(lire("pme/industrie_2014.csv"), "emploi"); E = {(q, m): estime(y, m) for q, y in Y.items() for m in ("SAR", "SDM")}
def detail(S): d = np.diag(S); return d, S.sum(1) - d, S.sum(0) - d                                    # ce que chacun garde, reçoit, envoie
e = E["industrie", "SAR"]; S = e["S"][1]; d, recu, envoi = detail(S); z = S[hors]; tri = np.sort(-z)[::-1]; cum = tri.cumsum() / tri.sum(); rang = np.argsort(-np.abs(envoi))

print(f"\n2. L'industrie, SAR, rho = {e['r']:.3f} : l'analphabétisme, 10 points de plus"); dm, im, tm = trois(S)
print(f"   direct {dm:.3f} ; indirect {im:.3f} ; total {tm:.3f} ; moyenne de l'indirect reçu {recu.mean():.3f}, de l'indirect envoyé {envoi.mean():.3f}")
print(f"   direct : de {d.max():.3f} ({nom[d.argmax()]}) à {d.min():.3f} ({nom[d.argmin()]}) ; reçu : de {recu.max():.3f} ({nom[recu.argmax()]}) à {recu.min():.3f} ({nom[recu.argmin()]}) ; envoyé : de {envoi.max():.3f} ({nom[envoi.argmax()]}) à {envoi.min():.3f} ({nom[envoi.argmin()]})")
print("   envoient le moins : " + ", ".join(f"{nom[i]} {envoi[i]:.3f}" for i in rang[:-6:-1]))
print(f"   les {len(z)} effets indirects : moyenne {z.mean():.4f}, médiane {np.median(z):.4f} ; entre voisines {S[C > 0].mean():.3f} en moyenne, soit {100*S[C > 0].sum()/z.sum():.0f} % du total pour {100*C.sum()/len(z):.0f} % des couples ; la moitié du total tient dans {np.searchsorted(cum, .5)+1} couples ({100*(np.searchsorted(cum, .5)+1)/len(z):.0f} %), 90 % dans {np.searchsorted(cum, .9)+1}")

print("\n3. Deux nombres et une carte : S = k V - (k - beta) I, avec k = beta + theta/rho"); FOR = {}
for (q, m), a in E.items(): k = a["b"][1] + a["t"][1] / a["r"]; F = k * a["V"] - (k - a["b"][1]) * I; FOR[q, m] = k, abs(F - a["S"][1]).max(), trois(a["S"][1]); x = FOR[q, m][2]; print(f"   {q:<10} {m} : rho {a['r']:+.3f}, k {k:+.3f} ; direct {x[0]:+.3f}, indirect {x[1]:+.3f}, total {x[2]:+.3f} ; écart de la formule {FOR[q, m][1]:.0e}")
u = [trois(e["S"][j]) for j in (0, 1)]; print(f"   SAR de l'industrie, indirect / direct : urbanisation {u[0][1]/u[0][0]:.3f}, analphabétisme {u[1][1]/u[1][0]:.3f}")

print("\n4. Un résumé qui cache deux signes : PME, SDM"); SP = E["PME", "SDM"]["S"][1]; zp = SP[hors]; print(f"   indirect moyen {zp.sum()/N:.3f} = {zp[zp < 0].sum()/N:.3f} ({(zp < 0).sum()} couples) {zp[zp > 0].sum()/N:+.3f} ({(zp > 0).sum()} couples)")
G = np.full((N, N), 99); np.fill_diagonal(G, 0); P = I.copy()
for q in range(1, 12): P = (P @ (C + I) > 0) * 1.; G[(P > 0) & (G == 99)] = q
ANN = [SP[G == q].sum() / N for q in range(1, G.max() + 1)]; print("   par distance, en pas : " + ", ".join(f"{q+1} : {v:+.3f}" for q, v in enumerate(ANN[:5])))

print("\n5. Une wilaya, une voix ? Un point d'analphabétisme en moins, dans une seule wilaya"); w = emploi / emploi.sum(); voix = -10 * S.sum(0) / N; nat = -10 * w @ S; rv, rn = (list(np.argsort(-x)) for x in (voix, nat)); par = -.1 * (emploi @ S) / pop * 1e5
print("   une wilaya, une voix (% moyen) : " + ", ".join(f"{nom[i]} {voix[i]:.2f}" for i in rv[:5]) + " ... " + ", ".join(f"{nom[i]} {voix[i]:.2f}" for i in rv[-4:]))
print("   poids de l'emploi (% de l'emploi industriel du pays) : " + ", ".join(f"{nom[i]} {nat[i]:.2f}" for i in rn[:5]) + " ... " + ", ".join(f"{nom[i]} {nat[i]:.2f}" for i in rn[-4:]))
i = nom.index("Alger"); print(f"   Alger : {rv.index(i)+1}e sur 48, puis {rn.index(i)+1}re ; part de l'emploi industriel {100*w[i]:.0f} % ; El Bayadh : {rv.index(nom.index('El Bayadh'))+1}re, puis {rn.index(nom.index('El Bayadh'))+1}e ; corrélation des rangs {np.corrcoef(np.argsort(rv), np.argsort(rn))[0, 1]:.2f}")
print(f"   si les 48 changent ensemble : {voix.sum():.1f} % et {nat.sum():.1f} %"); o = np.argsort(-par); print("   emplois pour 100 000 habitants de la wilaya qui change : " + ", ".join(f"{nom[i]} {par[i]:.0f}" for i in o[:4]) + " ... " + ", ".join(f"{nom[i]} {par[i]:.0f}" for i in o[-3:]) + f" ; Alger {par[nom.index('Alger')]:.0f}, rang {list(o).index(nom.index('Alger'))+1}")
CINQ = [(n, 10 * voix[list(c)].sum(), 10 * nat[list(c)].sum(), [nom[i] for i in c]) for n, c in (("les 5 premières, une voix chacune", rv[:5]), ("les 5 premières, poids de l'emploi", rn[:5]))]
for n, a, c, l in CINQ: print(f"   {n} : {a/10:.2f} % par wilaya en moyenne, {c/10:.2f} % de l'emploi du pays ({', '.join(l)})")

print("\n6. Une autre normalisation : W divisée par sa plus grande valeur propre"); lam = np.linalg.eigvalsh(C).max(); Ws = C / lam; a = estime(Y["industrie"], "SAR", W=Ws); Ss = a["S"][1]; x = trois(Ss); L = Ss.sum(1); print(f"   rho {a['r']:.3f} (borne 1) ; direct {x[0]:.3f}, indirect {x[1]:.3f}, total {x[2]:.3f} ; total reçu : de {L.min():.3f} ({nom[L.argmin()]}) à {L.max():.3f} (de {nom[L.argmax()]}) ; avec W par ligne : {S.sum(1).min():.3f} partout")

print("\n7. Une grille de 200 x 200 communes, sans V (rho = 0,524, beta = 1)"); m = 200; c = sum(np.pad(np.ones((m, m)), 1)[1 + a_:m + 1 + a_, 1 + b_:m + 1 + b_] for a_, b_ in ((0, 1), (0, -1), (1, 0), (-1, 0)))
def Wg(x, m=m, c=c): p = np.pad(x, ((0, 0), (1, 1), (1, 1))); return (p[:, 2:, 1:-1] + p[:, :-2, 1:-1] + p[:, 1:-1, 2:] + p[:, 1:-1, :-2]) / c
def Vg(x, r=.524):
    o = t = x
    for _ in range(40): t = r * Wg(t); o = o + t
    return o
un2 = np.ones((1, m, m)); total = Vg(un2).mean(); q = h.choice([-1., 1.], (30, m, m)); t = (q * Vg(q)).mean((1, 2)); print(f"   total {total:.3f} (exact {1/.476:.3f}) ; direct {t.mean():.4f}, marge {1.96*t.std(ddof=1)/30**.5:.4f} ; indirect {total-t.mean():.3f} ; V aurait {m**4:,} nombres".replace(",", " "))
