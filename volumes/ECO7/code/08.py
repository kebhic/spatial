"""ECO7, chapitre 8 : la pointure moyenne. Stabilité dans l'espace et le temps. NumPy, une minute.
   Depuis la racine du dépôt :  python volumes/ECO7/code/08.py"""
import csv, math
import numpy as np
D = "donnees/"; h = np.random.default_rng(708); np.set_printoptions(precision=2, suppress=True); GR = np.linspace(-.9, .95, 741); Z0 = np.abs(GR).argmin()
def tare(z, G=None):
    """Retire la moyenne de chaque territoire, puis celle de chaque date. Avec G (zone de chaque territoire) : celle de chaque date dans chaque zone."""
    z = z - z.mean(0)
    if G is None: return z - z.mean(1, keepdims=True)
    for u in np.unique(G): z[:, G == u] -= z[:, G == u].mean(1, keepdims=True)
    return z

print("1. Deux zones, trois communes chacune (exemple inventé)"); X6, YN, YS = np.array([1, 2, 3.]), np.array([7.5, 9, 13.5]), np.array([5.5, 6, 3.5]); c = lambda z: z - z.mean(); p = lambda y: c(X6) @ c(y) / (c(X6) @ c(X6)); pN, pS, pM = p(YN), p(YS), (p(YN) + p(YS)) / 2; s1 = sum(((c(y) - p(y) * c(X6)) ** 2).sum() for y in (YN, YS)); s0 = sum(((c(y) - pM * c(X6)) ** 2).sum() for y in (YN, YS)); F6 = (s0 - s1) / (s1 / 2); print(f"   pente Nord {pN:.0f}, Sud {pS:.0f}, commune {pM:.0f} ; restes au carré : une pente {s0:.0f}, deux pentes {s1:.0f} ; statistique {F6:.1f}")

def lire(f): return list(csv.DictReader(open(D + f, encoding="utf8")))
T0 = lire("algerie/wilayas_2008.csv"); code, nom, zone = [q["code"] for q in T0], [q["wilaya"] for q in T0], np.array([q["zone"] for q in T0]); N = 48; pop = np.array([float(q["population"]) for q in T0]); C = np.zeros((N, N))
for q in lire("algerie/contiguite_48.csv"): i, j = code.index(q["code_i"]), code.index(q["code_j"]); C[i, j] = C[j, i] = 1
W = C / C.sum(1, keepdims=True); LC = np.log(1 - np.outer(GR, np.linalg.eigvals(W).real)).sum(1) - np.log(1 - GR); PM = {(q["periode"], q["code"]): float(q["pme"]) for q in lire("pme/pme_48.csv")}; Y = np.log(1000 * np.array([[PM[f"{a}-12", k] for k in code] for a in range(2003, 2023)]) / pop); TROIS = np.array([n in ("Tissemsilt", "Naâma", "Tamanrasset") for n in nom]); DAT = range(2008, 2020)
def film(t, R, rupture=None, r=(0, 0)):
    """Des histoires des PME à partir de fin 2003, avec l'élan t (corrigé au chapitre 6) et sans écho. rupture = (année, élan ensuite) ; r = écho avant, écho après 2013."""
    u = Y[1:] - t * Y[:-1]; e = tare(u); s = math.sqrt((e ** 2).sum() / 47 / 18); m = u - e; A = [np.linalg.inv(np.eye(N) - q * W) for q in r]; o = []
    for _ in range(R):
        y = [Y[0]]
        for k in range(19): a = 2004 + k; tt = rupture[1] if rupture and a >= rupture[0] else t; ec = r[a > 2013]; f = tt * (y[-1] - y[-1].mean()) + t * y[-1].mean() + m[k]; y.append(f + A[a > 2013] @ (s * h.normal(size=N)) if ec else f + s * h.normal(size=N))
        o.append(np.array(y))
    return o
def rupture(Y, separe):
    """Pour chaque date possible : élan avant, élan après, statistique de Chow. separe : chaque époque a ses propres effets de wilaya."""
    o = []; n = Y.shape[1] - 1
    for a in DAT:
        k = a - 2004
        if separe:
            E = [(tare(Y[i + 1:j + 1]), tare(Y[i:j])) for i, j in ((0, k), (k, 19))]; ll, ly, yy = (np.array([(p * q).sum() for p, q in z]) for z in ([(l, l) for _, l in E], [(l, y) for y, l in E], [(y, y) for y, _ in E])); t = ly / ll; s1 = (yy - ly ** 2 / ll).sum(); s0 = yy.sum() - ly.sum() ** 2 / ll.sum(); d = n * 17 - 2
        else:
            y, l, A = tare(Y[1:]).ravel(), Y[:-1], (np.arange(19) >= k)[:, None]; Z = np.column_stack([tare(l * ~A).ravel(), tare(l * A).ravel()]); G = Z.T @ Z; b = Z.T @ y; t = np.linalg.solve(G, b); s1 = y @ y - b @ t; x = Z.sum(1); s0 = y @ y - (x @ y) ** 2 / (x @ x); d = n * 18 - 2
        o.append((t[0], t[1], (s0 - s1) / (s1 / d)))
    return np.array(o)

print("\n2. L'élan des PME a-t-il changé ?"); MON = film(.947, 1000); RU, SEU, PV, FA = {}, {}, {}, {}
for n, sep, gar in (("époques séparées", True, slice(None)), ("sans les trois wilayas", True, ~TROIS), ("effets communs", False, slice(None))):
    q = RU[n] = rupture(Y[:, gar], sep); s = np.array([rupture(z[:, gar], sep) for z in MON]); m = s[:, :, 2].max(1); k = q[:, 2].argmax(); SEU[n] = np.quantile(m, .95); PV[n] = 100 * (m >= q[k, 2]).mean(); FA[n] = 100 * (s[:, 6, 2] > 3.84).mean(), 100 * (m > 3.84).mean(); print(f"   {n:<26} plus forte en {DAT[k]} : élan {q[k, 0]:.2f} puis {q[k, 1]:.2f}, statistique {q[k, 2]:.1f} ; dans un monde stable : étoile en 2014 {FA[n][0]:.0f} %, étoile à la meilleure date {FA[n][1]:.0f} % ; vrai seuil {SEU[n]:.1f}, probabilité {PV[n]:.0f} %")
    if n == "époques séparées": EC = s[:, 7, 0] - s[:, 7, 1]; print(f"      en 2015, monde stable : écart moyen {EC.mean():.2f} (écart-type {EC.std():.2f}) ; observé {q[7, 0]-q[7, 1]:.2f}")
S15 = {n: [int(PM[p, code[nom.index(n)]]) for p in ("2014-12", "2015-06", "2015-12", "2016-12")] for n in ("Tissemsilt", "Naâma", "Tamanrasset")}; tot = [sum(PM[p, k] for k in code) for p in ("2015-06", "2015-12")]; VA = np.array([PM["2015-12", k] / PM["2015-06", k] - 1 for k in code]); print(f"      de juin à décembre 2015, le pays gagne {100*(tot[1]/tot[0]-1):.1f} % ; " + " ; ".join(f"{n} {v[1]} puis {v[2]} ({100*(v[2]/v[1]-1):+.0f} %)" for n, v in S15.items()) + f" ; les 45 autres entre {100*VA[~TROIS].min():+.0f} et {100*VA[~TROIS].max():+.0f} %")
YE = Y.copy(); a, b = nom.index("Tissemsilt"), nom.index("Naâma"); LP = np.log(1000 / pop); BR = Y - LP; YE[12:, a], YE[12:, b] = BR[12:, b] + LP[a], BR[12:, a] + LP[b]; ECH = rupture(YE, True)[:, 2]; RAD = {(q["periode"], q["wilaya"]): q["radiations"] for q in lire("pme/pme_48.csv")}; print(f"      si l'on échange Tissemsilt et Naâma à partir de fin 2015 : la statistique de 2015 est de {ECH[7]:.1f}, la plus forte de {ECH.max():.1f} en {DAT[ECH.argmax()]}"); print("      radiations dans l'année : " + " ; ".join(f"{n} " + ", ".join(f"{y} {RAD[f'{y}-12', n] or '?'}" for y in (2011, 2012, 2014, 2017, 2018, 2019, 2021, 2022)) for n in ("Tissemsilt", "Naâma")))
INF = np.array([RU["époques séparées"][7, 2] - rupture(np.delete(Y, i, 1), True)[7, 2] for i in range(N)]); o = np.argsort(-INF); print("   statistique de 2015 perdue si l'on retire : " + ", ".join(f"{nom[i]} {INF[i]:.1f}" for i in o[:4]))

print("\n3. L'élan est-il le même dans chaque zone ?"); ZO = ("Nord", "Hauts-Plateaux", "Sud"); MZ = [(zone == z) * 1. for z in ZO]
def zones(Y, G=None):
    y, l = tare(Y[1:], G).ravel(), Y[:-1]; Z = np.column_stack([tare(l * m, G).ravel() for m in MZ]); b, r = np.linalg.lstsq(Z, y, rcond=None)[:2]; x = Z.sum(1); s0 = y @ y - (x @ y) ** 2 / (x @ x); return b, float((s0 - r[0]) / (r[0] / (47 * 18 - 3 if G is None else 45 * 18 - 3)))
ZR = {}
for n, G in (("dates communes", None), ("dates par zone", zone)): b, s = zones(Y, G); m = np.array([zones(z, G)[1] for z in MON]); ZR[n] = b, s, np.quantile(m, .95), 100 * (m >= s).mean(); print(f"   {n:<15} " + ", ".join(f"{z} {t:.3f}" for z, t in zip(ZO, b)) + f" ; statistique {s:.1f}, seuil {ZR[n][2]:.1f}, probabilité {ZR[n][3]:.1f} %")

print("\n4. L'écho, par fenêtres de 7 ans"); FE = range(2004, 2017)
GAR = ~TROIS; W45 = C[np.ix_(GAR, GAR)]; W45 = W45 / W45.sum(1, keepdims=True); LC45 = np.log(1 - np.outer(GR, np.linalg.eigvals(W45).real)).sum(1) - np.log(1 - GR)
def echo(Y, dyn=True):
    """Écho d'une fenêtre, vraisemblance corrigée du chapitre 4. Rend rho et LR(rho = 0)."""
    y, l = Y[1:], Y[:-1]; T, n = y.shape; M, Lc = (W, LC) if n == N else (W45, LC45); a, b = tare(y).ravel(), tare(y @ M.T).ravel()
    if dyn: Z = np.column_stack([tare(l).ravel(), tare(l @ M.T).ravel()]); Q = np.linalg.inv(Z.T @ Z) @ Z.T; a, b = a - Z @ (Q @ a), b - Z @ (Q @ b)
    L = (T - 1) * Lc - (n - 1) * (T - 1) / 2 * np.log(a @ a - 2 * GR * (a @ b) + GR ** 2 * (b @ b)); k = min(max(L.argmax(), 1), len(GR) - 2); return GR[k] + (GR[1] - GR[0]) * (L[k - 1] - L[k + 1]) / 2 / (L[k - 1] - 2 * L[k] + L[k + 1]), 2 * (L[k] - L[Z0])
fen = lambda Y, dyn=True: np.array([echo(Y[a - 2004:a - 2004 + 8], dyn) for a in FE]); FO, FS = fen(Y), fen(Y, False); MF, MS = (np.array([fen(z, d) for z in MON]) for d in (True, False)); BA = np.quantile(MF[:, :, 0], [.025, .975], axis=0); BS = np.quantile(MS[:, :, 0], [.025, .5, .975], axis=0); mm = MF[:, :, 1].max(1); SF, PF = np.quantile(mm, .95), 100 * (mm >= FO[:, 1].max()).mean()
print("   avec élan : " + ", ".join(f"{a}-{a+6} {r:.2f}" for a, (r, _) in zip(FE, FO))); print(f"   la plus forte statistique {FO[:, 1].max():.1f} ; vrai seuil pour 13 fenêtres {SF:.1f}, probabilité {PF:.0f} % ; étoile à tort dans une fenêtre donnée {100*(MF[:, 0, 1] > 3.84).mean():.0f} %, dans une au moins {100*(mm > 3.84).mean():.0f} %"); F45 = fen(Y[:, GAR]); m45 = np.array([fen(z[:, GAR])[:, 1].max() for z in MON]); S45, P45 = np.quantile(m45, .95), 100 * (m45 >= F45[:, 1].max()).mean(); print("   sans les trois wilayas : " + ", ".join(f"{r:.2f}" for r, _ in F45) + f" ; plus forte statistique {F45[:, 1].max():.1f}, seuil {S45:.1f}, probabilité {P45:.0f} %"); print("   sans élan : " + ", ".join(f"{r:.2f}" for r, _ in FS) + " ; mondes stables sans écho, au milieu : " + ", ".join(f"{r:.2f}" for r in BS[1]))

print("\n5. Verrions-nous un vrai changement ?"); PU = {}
for t2 in (.93, .90, .85): q = [rupture(z, False)[:, 2].max() for z in film(.947, 300, (2014, t2))]; PU[t2] = 100 * (np.array(q) > SEU["effets communs"]).mean()
for r2 in (.15, .30, .45): q = [fen(z)[:, 1].max() for z in film(.947, 300, None, (0, r2))]; PU["r", r2] = 100 * (np.array(q) > SF).mean()
print("   élan de 0,95 avant 2014, puis " + ", ".join(f"{t:.2f} : vu dans {PU[t]:.0f} %" for t in (.93, .90, .85))); print("   écho nul avant 2014, puis " + ", ".join(f"{r:.2f} : vu dans {PU['r', r]:.0f} %" for r in (.15, .30, .45)))
