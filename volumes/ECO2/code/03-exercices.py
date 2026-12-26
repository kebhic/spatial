"""Recalcule les nombres du chapitre 3 et de ses corrigés.   python volumes/ECO2/code/03-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("03.py")))
norm, seuil, puis, moran, km, D, nom, y, q, pts, hors = (g[k] for k in ("normaliser", "par_seuil", "puissance", "moran", "grand_cercle", "D", "nom", "y", "q", "pts", "hors"))
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
d = lambda a, b: D[nom.index(a), nom.index(b)]
def groupes(B):
    vu, c = set(), 0
    for i in range(len(B)):
        if i in vu: continue
        c += 1; p = [i]
        while p:
            j = p.pop()
            if j not in vu: vu.add(j); p += list(np.flatnonzero(B[j]))
    return c
def relie(D):                                             # plus petit seuil qui relie tout : dichotomie sur les distances
    v = np.unique(D[D > 0]); a, b = 0, len(v) - 1
    while a < b:
        m = (a + b) // 2
        if groupes(seuil(D, v[m])) == 1: b = m
        else: a = m + 1
    return v[a]
etoile = lambda D: (D + np.diag([np.inf] * len(D))).min(1).max()
# Texte
egal([d("Béjaïa", "Jijel"), d("Béjaïa", "Bordj Bou Arreridj"), d("Béjaïa", "Alger"), d("Béjaïa", "Sétif")], [61, 81, 178, 69], .5)
deg = math.pi * 6371 / 180; ns, eo = .26221 * deg, .25976 * deg * math.cos(math.radians(36.60)); egal([deg, ns, eo, math.hypot(ns, eo), d("Alger", "Blida")], [111.19, 29.16, 23.19, 37.3, 37.3], .06)
egal([d("Sétif", "Béjaïa"), d("Sétif", "Bordj Bou Arreridj")], [69.4, 60.0], .06)
egal([math.dist(q[nom.index("Sétif")], q[nom.index(v)]) for v in ("Béjaïa", "Bordj Bou Arreridj")], [.654, .663], 6e-4)
egal(etoile(D), 721.6, .06); egal(relie(D), 721.6, .06); egal([d("Tindouf", "Béchar"), d("Blida", "Médéa")], [722, 24], .5)
c = [(float(p["lon_centre"]), float(p["lat_centre"])) for p in pts]; E = np.array([[km(a, b) for b in c] for a in c])
b = nom.index("Béjaïa"); assert nom[(E[b] + np.where(np.arange(48) == b, np.inf, 0)).argmin()] == "Bordj Bou Arreridj"
e = [km(u, v) for u, v in zip(q, c)]; egal([max(e), np.median(e)], [214, 22], .5); assert nom[int(np.argmax(e))] == "Adrar"
# Corrigés
r = np.array([0, 10, 30, 60.]); L = abs(r[:, None] - r); assert etoile(L) == 30; egal(norm(seuil(L, 30)) @ [8, 12, 4, 6], [8, 6, 8.67, 4])      # 1
egal(norm(puis(g["D3"], 2)) @ g["y3"], [34.71, 28.29, 13.60]); egal(norm(puis(g["D3"], 1)) @ g["y3"], [32.5, 26.67, 14.29])                  # 2
egal([deg * math.cos(math.radians(x)) for x in (36.73, 22.79)], [89.1, 102.5], .06)                                                          # 3
egal(math.log(10) / math.log(2), 3.32); w = np.exp([-1, -2.]); egal(w / w.sum(), [.731, .269], 6e-4)                                        # 4, 5
s1, s2 = etoile(E), relie(E); egal([s1, s2], [490, 533], .5); assert groupes(seuil(E, s1)) == 2                                             # 7
i, j, o = (nom.index(v) for v in ("Tamanrasset", "Illizi", "Ouargla")); egal([E[i, j], E[o, j]], [487, 533], .5)
B = seuil(E, 490); assert [nom[k] for k in np.flatnonzero(B[i])] == ["Illizi"] and [nom[k] for k in np.flatnonzero(B[j])] == ["Tamanrasset"]
r = np.array([0, 1, 10, 11.]); L = abs(r[:, None] - r); assert (etoile(L), relie(L)) == (1, 9)                                               # 8
print("Tous les nombres du chapitre 3 et de ses corrigés sont confirmés.")
