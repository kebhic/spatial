"""Recalcule les nombres du chapitre 4 et de ses corrigés.   python volumes/ECO2/code/04-exercices.py"""
import contextlib, csv, io, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("04.py")))
pp, norm, grp, moran, D, H, nom, y, pts, D5, y5 = (g[k] for k in ("plus_proches", "normaliser", "groupes", "moran", "D", "H", "nom", "y", "pts", "D5", "y5"))
def egal(a, b, tol=6e-4): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
rec = lambda K: int((K * K.T).sum() / 2); uni = lambda K: int(((K + K.T) > 0).sum() / 2)
def choix(K, v): return {nom[j] for j in np.flatnonzero(K[nom.index(v)])}
def par(K, v): return {nom[j] for j in np.flatnonzero(K[:, nom.index(v)])}
# Texte : cinq communes, puis le tableau
K = pp(D5, 2); assert (rec(K), uni(K)) == (3, 7) and list(K.sum(0)) == [1, 3, 4, 2, 0]; egal(K @ y5 / 2, [25, 20, 30, 25, 35]); assert ((K * K.T).sum(1) == 0).tolist() == [False] * 4 + [True]
for k, a in {1: (15, 15, 12, 2, 722, .453), 2: (1, 34, 2, 4, 813, .466), 3: (1, 51, 1, 5, 1019, .348), 4: (1, 65, 1, 7, 1094, .282), 5: (1, 79, 1, 9, 1183, .248), 6: (1, 98, 1, 12, 1244, .206), 8: (1, 139, 0, 14, 1289, .124), 10: (1, 177, 0, 18, 1340, .090)}.items():
    K = pp(D, k); r = K.sum(0); assert (len(grp(K)), rec(K), int((r == 0).sum()), int(r.max()), round(H[:, k - 1].max())) == a[:5], k
    egal(moran(K / k, y), a[5]); assert rec(K) + uni(K) == 48 * k and r.max() <= 6 * k
K1 = pp(D, 1); assert all(sum(K1[a, b] * K1[b, a] for a in c for b in c) == 2 for c in grp(K1))        # une paire par groupe
K = pp(D, 4); assert choix(K, "Tamanrasset") == {"Illizi", "Adrar", "Ouargla", "Ghardaïa"} and par(K, "Tamanrasset") == {"Illizi"}
assert choix(K, "Tindouf") == {"Béchar", "Adrar", "Naâma", "Tlemcen"} and not par(K, "Tindouf") and not par(pp(D, 6), "Tindouf") and par(pp(D, 7), "Tindouf")
assert "Tamanrasset" not in choix(K, "Adrar") and H[nom.index("Alger"), 3] < 60.5
c = [p["code"] for p in pts]; T = np.zeros((48, 48))
for r in csv.DictReader(open("donnees/algerie/contiguite_48.csv", encoding="utf8")): a, b = c.index(r["code_i"]), c.index(r["code_j"]); T[a, b] = T[b, a] = 1
assert int((K * T).sum()) == 158 and int((abs(np.linalg.eigvals(K / 4).imag) > 1e-9).sum()) == 18
egal(H[nom.index("Batna"), :6], [88.31, 88.75, 91.95, 98.31, 98.40, 99.77], 6e-3)
# Le piège des ex aequo : même grille, fichier trié autrement
p = np.array([(i, j) for i in range(5) for j in range(5)], float)
def voisins_centre(ordre, k): q = p[ordre]; d = np.hypot(*(q[:, None] - q).transpose(2, 0, 1)); i = int(np.flatnonzero((q == 2).all(1))[0]); return {tuple(q[j]) for j in np.flatnonzero(pp(d, k)[i])}
a, b = np.arange(25), np.arange(25)[::-1]; assert voisins_centre(a, 3) != voisins_centre(b, 3) and voisins_centre(a, 4) == voisins_centre(b, 4) and voisins_centre(a, 8) == voisins_centre(b, 8)
# Corrigés
L = pp(D5, 1); egal(L @ y5, [20, 10, 20, 30, 40]); assert len(grp(L)) == 1 and rec(L) == 1                  # 1
assert uni(K) == 127; egal(2 * 127 / 48, 5.29, 6e-3); assert (rec(pp(D, 5)), uni(pp(D, 5))) == (79, 161)      # 3, 4
B = K * (D <= 300); s = B.sum(1); assert int(B.sum()) == 171 and {nom[i] for i in np.flatnonzero(s == 0)} == {"Adrar", "Tamanrasset", "Illizi", "Tindouf"}   # 8
assert {nom[i]: int(s[i]) for i in np.flatnonzero((s > 0) & (s < 4))} == {"Béchar": 1, "Ouargla": 2}
V = (D <= 300).sum(1) - 1; assert {nom[i] for i in np.flatnonzero(V == 0)} == {"Adrar", "Tamanrasset", "Illizi", "Tindouf"}
print("Tous les nombres du chapitre 4 et de ses corrigés sont confirmés.")
