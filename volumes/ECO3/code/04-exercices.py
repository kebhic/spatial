"""Recalcule les nombres du chapitre 4 d'ECO3 et de ses corrigés.   python volumes/ECO3/code/04-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("04.py")))
V3, S3, Q3, POI, CAS, PREV, OUBLI, W, I, XU, XA, pme, nom = (g[q] for q in "V3 S3 Q3 POI CAS PREV OUBLI W I XU XA pme nom".split())
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(V3 @ [3, 0, 0], [3.5, 1, .5], 1e-9); egal(np.diag(S3), [1.83, 2, 1.83]); egal([Q3[1, 1], Q3[1, 0], Q3[1, 2]], [1.5, -.75, -.75], 1e-9); egal(POI, [.5, .5], 1e-9); egal(20 + POI @ [4, 2], 23, 1e-9)
# Variance de la différence, vérifiée par simulation (avec la transposée)
l = CAS["pme"]["l"]; V = np.linalg.inv(I - l * W); H = np.linalg.pinv(XU); A = I - l * W; Z = A @ XU; G = np.linalg.inv(Z.T @ Z) @ Z.T @ A; u = V @ np.random.default_rng(4).normal(size=(48, 400000)); egal(np.cov((H - G) @ u), H @ V @ V.T @ H.T - np.linalg.inv(Z.T @ Z), .01); F = H @ V @ V @ H.T; assert abs(F[0, 1] - F[1, 0]) > 1e-4
# Application
i, p, q = CAS["ind"], CAS["pme"], CAS["pme2"]; egal([i["l"], i["H"], i["pH"], i["pHs"], i["pfcs"]], [.53, 8.58, .014, .007, .012]); egal([*i["bo"][1:], *i["so"][1:], *i["b"][1:], *i["sb"][1:]], [-.11, -.89, .07, .20, 0, -.60, .06, .16]); egal(1 - i["b"][2] / i["bo"][2], 1 / 3, .02)
egal([p["l"], p["lr"], p["plr"], p["H"], p["pHs"], p["fc"], p["pfcs"], p["b"][1], p["sb"][1], p["Hc"]], [.55, 9.86, .002, 1.44, .27, 1.53, .26, .083, .035, 6.08]); egal(100 * (math.exp(p["b"][1]) - 1), 9, .5); egal([q["l"], q["plr"], q["b"][1], q["sb"][1], p["R2"], q["R2"]], [-.14, .77, -.059, .038, .04, .36]); egal([min(p["aic"]), min(q["aic"])], [45.3, 21.4], .051); assert min(p["aic"]) == p["aic"][1] and min(q["aic"]) == q["aic"][2]; egal([p["mor"], q["mor"]], [.32, -.02])
egal([OUBLI[k, "oublié"][j] for k in ("l'analphabétisme agit chez soi", "et aussi chez les voisines") for j in (0, 1)], [.16, 14, .60, 96], .51); egal(OUBLI["l'analphabétisme agit chez soi", "oublié"][0], .16); egal(OUBLI["et aussi chez les voisines", "oublié"][0], .60); egal(OUBLI["et aussi chez les voisines", "oublié"][2], 70, .6)
e = lambda n: [100 * (math.exp(v) - 1) for v in PREV[n][:4]]; egal(e("pme"), [51, 44, 51, 45], .6); egal(e("pme2")[2:], [42, 51], .6); egal(e("ind")[2:], [76, 67], .6)
ZA = np.column_stack([XA, W @ XA[:, 1:]]); K0 = 24 * (math.log(2 * math.pi) + 1); egal([14 - 2 * (float(g["sem"](pme, ZA)[0][0]) - K0), 12 - 2 * (float(g["mco"](pme, ZA)) - K0), q["aic"][2], q["aic"][1]], [21.0, 21.2, 21.4, 37.6], .051)   # SDEM, SLX, SDM, SEM
# Corrigés
egal(V3 @ [0, 3, 0], [2, 4, 2], 1e-9); d, v = .055 - .083, .042 ** 2 - .035 ** 2; egal([v, d * d / v], [.00054, 1.45], 6e-3); egal([p["bo"][1], p["so"][1]], [.055, .042], 6e-4); egal([Q3[0, 0], Q3[0, 1], Q3[0, 2]], [1.0625, -.75, .0625], 1e-9); egal([-Q3[0, 1] / Q3[0, 0], -Q3[0, 2] / Q3[0, 0]], [.706, -.059], 6e-4)   # 1, 3, 4
for w, t in (("Bejaia", (18.3, 26.6, 42.4)), ("Tipaza", (19.1, 18.1, 62.2))): k = nom.index(w); egal([*np.exp(PREV["pme"][4][k]), math.exp(pme[k])], t, .051)                             # 6
print("Tous les nombres du chapitre 4 d'ECO3 et de ses corrigés sont confirmés.")
