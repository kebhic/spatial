"""Contrôle les données de l'eau et recalcule les nombres de l'atlas.   python donnees/eau/controler.py      Demande numpy."""
import csv
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[1]; L = lambda p: list(csv.DictReader(open(R / p, encoding="utf8"))); B = L("algerie/wilayas_2008.csv"); cd = [r["code"] for r in B]; pop = np.array([float(r["population"]) for r in B]); T = L("eau/credits_48.csv"); nom = {r["code"]: r["wilaya"] for r in T}; nom = [nom[c] for c in cd]; SS = ["eau_potable", "assainissement", "forages", "retenues", "autre"]
D, S = np.zeros((2, 12, 48, 5)); vus = set()
for r in T: k = int(r["annee"]) - 2006, cd.index(r["code"]), SS.index(r["sous_secteur"]); assert k not in vus; vus.add(k); D[k], S[k] = float(r["dotation_kda"]), float(r["consommation_kda"])
assert len(vus) == 12 * 48 * 5; W = np.zeros((48, 48))
for r in L("algerie/contiguite_48.csv"): i, j = cd.index(r["code_i"]), cd.index(r["code_j"]); W[i, j] = W[j, i] = 1
W /= W.sum(1, keepdims=True); h = np.random.default_rng(12); PERM = [h.permutation(48) for _ in range(9999)]
def moran(v): z = v - v.mean(); I = z @ W @ z / (z @ z); return round(float(I), 2), (1 + sum(z[p] @ W @ z[p] / (z @ z) >= I for p in PERM)) / 10000
C = L("eau/centre.csv"); cs = sum(float(r["consommation_kda"]) for r in C); s, d = S.sum(2), D.sum(2)
print(f"48 wilayas, 2006 à 2017 : dotation {d.sum() / 1e6:.0f}, consommation {s.sum() / 1e6:.0f} milliards de DA, soit {100 * s.sum() / d.sum():.0f} % ; administration centrale et agences : {cs / 1e6:.0f} milliards, {100 * cs / (cs + s.sum()):.0f} % du total")
for a in range(12): print(2006 + a, f"consommation {s[a].sum() / 1e6:.1f} milliards, {1000 * s[a].sum() / pop.sum():.0f} DA par habitant, taux {100 * s[a].sum() / d[a].sum():.0f} %")
print("parts :", {k: round(float(100 * S[..., i].sum() / s.sum()), 1) for i, k in enumerate(SS)}); H = 1000 * s.sum(0) / pop; t = 100 * s.sum(0) / d.sum(0); o, q = np.argsort(-H), np.argsort(-t)
print("DA par habitant, cumul :", round(1000 * s.sum() / pop.sum()), [(nom[i], round(H[i])) for i in o[:4]], [(nom[i], round(H[i])) for i in o[-4:]]); print("taux :", [(nom[i], round(t[i])) for i in q[:4]], [(nom[i], round(t[i])) for i in q[-4:]])
print("Moran : dépense par habitant", moran(H), "; taux", moran(t)); x, y = np.log(pop), np.log(H); b = np.polyfit(x, y, 1); e = y - np.polyval(b, x); print(f"pente de la dépense par habitant sur la population (logarithmes) {b[0]:.2f}, corrélation {np.corrcoef(x, y)[0, 1]:.2f} ; Moran des résidus", moran(e))
z = np.log(s / pop); print("corrélation d'une année à la suivante :", round(min(np.corrcoef(z[a], z[a - 1])[0, 1] for a in range(1, 12)), 2), "à", round(max(np.corrcoef(z[a], z[a - 1])[0, 1] for a in range(1, 12)), 2)); u = np.unravel_index(np.argsort(-abs(np.diff(np.log(s), axis=0)).ravel())[:5], (11, 48)); print("plus fortes variations :", [(nom[i], 2006 + a, round(s[a, i] / 1e6, 2), 2007 + a, round(s[a + 1, i] / 1e6, 2)) for a, i in zip(*u)])
print("consommation supérieure à la dotation :", [(nom[i], 2006 + a, round(100 * s[a, i] / d[a, i])) for a, i in zip(*np.where(s > d * 1.005))])
for n in ("Béjaïa", "Djelfa", "Alger", "Tindouf"): i = nom.index(n); print(n, "rang", int((H > H[i]).sum()) + 1, round(H[i]), "taux", round(t[i]), "2006", round(d[0, i]), round(s[0, i]), "2017", round(d[-1, i]), round(s[-1, i]))
