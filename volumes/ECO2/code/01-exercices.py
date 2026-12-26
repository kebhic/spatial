"""Recalcule les nombres du chapitre 1 et de ses corrigés.   python volumes/ECO2/code/01-exercices.py"""
import contextlib, io, runpy
from pathlib import Path
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("01.py")))
grille, ordres, par, liens, v, six, t, O = (g[k] for k in ("grille", "ordres", "par_ordre", "depuis_liens", "v", "six", "t", "O"))
L = lambda w: sum(map(len, w.values())) // 2
assert (L(grille(4, 4, "tour")), L(grille(4, 4, "reine"))) == (24, 42)                                       # 1
assert ordres(six, "Jijel") == {"Jijel": 0, "Béjaïa": 1, "Sétif": 1, "Tizi Ouzou": 2, "Bouira": 2, "B. B. Arreridj": 2}  # 2
hexa = {(q, r): {(q + a, r + b) for a, b in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)) if abs(q + a) < 7 and abs(r + b) < 7} for q in range(-6, 7) for r in range(-6, 7)}
assert par(hexa, (0, 0))[:4] == [6, 12, 18, 24]                                                              # 4
for n in range(2, 9): c = liens([(i, i + 1) for i in range(n - 1)]); assert L(c) == n - 1 and max(ordres(c, 0).values()) == n - 1   # 5
for m in (21, 15):                                                                                            # propriétés 4k et 8k
    for regle, a in (("tour", 4), ("reine", 8)): p = par(grille(m, m, regle), (m // 2, m // 2)); assert all(p[k - 1] == a * k for k in range(1, m // 2 + 1))
assert all(O[a][c] <= O[a][b] + O[b][c] for a in v for b in v for c in v)                                     # 6
moy = lambda c: sum(O[c].values()) / 47
print("7.", par(v, "15"), round(moy("15"), 2), par(v, "17"), round(moy("17"), 2), par(v, "23"), round(moy("23"), 2))
m = max(max(o.values()) for o in O.values()); X = {frozenset((t[a]["wilaya"], t[b]["wilaya"])) for a in v for b in v if O[a][b] == m}
assert m == 9 and X == {frozenset(("Ain Temouchent", "Annaba")), frozenset(("Annaba", "Tlemcen"))}
assert all(sum(par(v, c)) == 47 for c in v) and L(six) == 9
print("Tous les nombres du chapitre 1 et de ses corrigés sont confirmés.")
