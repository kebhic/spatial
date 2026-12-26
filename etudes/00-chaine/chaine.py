"""Étude 00 : la chaîne complète, de la carte à l'indice de Moran, deux fois : à la main, puis avec PySAL.
   python etudes/00-chaine/chaine.py          Demande numpy, pandas, libpysal et esda."""
import json
from pathlib import Path
import numpy as np, pandas as pd

ICI = Path(__file__).parent
D = ICI.parent.parent / "donnees" / "algerie"
t = pd.read_csv(D / "wilayas_2008.csv", dtype={"code": str}).sort_values("code").reset_index(drop=True)
e = pd.read_csv(D / "contiguite_48.csv", dtype={"code_i": str, "code_j": str})
n = len(t); rang = {c: i for i, c in enumerate(t.code)}

# 1. W : contiguïté binaire C, puis normalisation par ligne
C = np.zeros((n, n))
for a, b in zip(e.code_i, e.code_j):
    C[rang[a], rang[b]] = C[rang[b], rang[a]] = 1
d = C.sum(1); W = C / d[:, None]

# 2. Spectre. W est semblable à la matrice symétrique D^(-1/2) C D^(-1/2) : ses valeurs propres sont réelles.
vp = np.linalg.eigvalsh(C / np.sqrt(np.outer(d, d)))
bas, haut = 1 / vp[0], 1 / vp[-1]

# 3. Indice de Moran, à la main
def moran(y):
    z = y - y.mean()
    return n / W.sum() * (z @ W @ z) / (z @ z)

def moments_normaux():
    S0 = W.sum(); S1 = ((W + W.T) ** 2).sum() / 2; S2 = ((W.sum(1) + W.sum(0)) ** 2).sum()
    E = -1 / (n - 1)
    V = (n * n * S1 - n * S2 + 3 * S0 ** 2) / (S0 ** 2 * (n * n - 1)) - E ** 2
    return E, V

from esda.moran import Moran
from libpysal.weights import W as Poids
w = Poids({i: list(np.flatnonzero(C[i])) for i in range(n)}, silence_warnings=True)
r = {"n": n, "liens": len(e), "voisins_moyen": d.mean(), "voisins_min": int(d.min()), "voisins_max": int(d.max()),
     "densite_pct": 100 * C.sum() / (n * (n - 1)), "vp_min": vp[0], "vp_max": vp[-1], "rho_min": bas, "rho_max": haut,
     "logdet_05": np.linalg.slogdet(np.eye(n) - .5 * W)[1], "logdet_05_vp": np.log(1 - .5 * vp).sum()}
assert abs(r["logdet_05"] - r["logdet_05_vp"]) < 1e-10
E, V = moments_normaux(); r["moran_esperance"], r["moran_variance"] = E, V
for v in ("analphabetisme", "urbanisation"):
    y = t[v].to_numpy(float); I = moran(y)
    np.random.seed(2026); m = Moran(y, w, transformation="r", permutations=9999)
    assert abs(m.I - I) < 1e-12 and abs(m.VI_norm - V) < 1e-12
    r[v] = {"I": I, "z": (I - E) / V ** .5, "p_permutation": m.p_sim}

# 4. Multiplicateur spatial S = (I - rho W)^(-1), effets moyens, à rho = 0,5
S = np.linalg.inv(np.eye(n) - .5 * W)
r["effet_direct_05"] = np.trace(S) / n; r["effet_total_05"] = S.sum() / n
k = rang["06"]; r["choc_bejaia_05"] = {"chez_soi": S[k, k], "ailleurs": S[:, k].sum() - S[k, k]}
r["voisins_bejaia"] = [t.wilaya[j] for j in np.flatnonzero(C[k])]
(ICI / "resultats_python.json").write_text(json.dumps(r, indent=1, ensure_ascii=False, default=float), encoding="utf8")
print(json.dumps(r, indent=1, ensure_ascii=False, default=float))
