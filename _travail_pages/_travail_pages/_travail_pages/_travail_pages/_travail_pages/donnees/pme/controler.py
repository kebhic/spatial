"""Contrôle des fichiers de donnees/pme. Bibliothèque standard seule.   python donnees/pme/controler.py"""
import csv
from collections import defaultdict
from pathlib import Path
ICI = Path(__file__).parent; lire = lambda f: list(csv.DictReader(open(ICI / f, encoding="utf8")))
# Totaux nationaux imprimés dans les bulletins (48 wilayas ; en 2022, sans les dix nouvelles wilayas : 596 et 391 PME)
PME = {"2003-12": 207949, "2010-06": 361368, "2012-12": 420117, "2013-12": 459414, "2014-06": 482130, "2015-06": 520875, "2015-12": 537901, "2017-12": 609344, "2018-06": 628219, "2020-12": 689383, "2021-12": 720495, "2022-06": 742089 - 596, "2022-12": 762769 - 391}
S, F = defaultdict(dict), defaultdict(dict)
for r in lire("pme_48.csv"):
    S[r["periode"]][r["code"]] = int(r["pme"])
    if r["creations"]: F[r["periode"]][r["code"]] = tuple(int(r[k]) for k in ("creations", "radiations", "reactivations"))
assert len(S) == 39 and all(len(v) == 48 for v in S.values())
for p, t in PME.items(): assert sum(S[p].values()) == t, p
n = 0
for p, v in F.items():
    o = f"{int(p[:4]) - 1}-12"
    if o in S:
        for c, (a, b, d) in v.items(): assert S[o][c] + a - b + d == S[p][c], (p, c); n += 1
print(f"PME : {len(S)} dates, {len(PME)} totaux nationaux retrouvés, {n} identités « ouverture + mouvements = clôture » vérifiées")
mauvais = [c for c in F["2022-06"] if F["2022-06"][c][0] > F["2022-12"][c][0]]; print("juin 2022 : créations du semestre supérieures à celles de l'année dans", len(mauvais), "wilayas"); assert len(mauvais) == 14
A = defaultdict(lambda: [0, 0, 0])
for r in lire("ansej_48.csv"):
    for i, k in enumerate(("projets", "investissement_kda", "emplois")): A[r["periode"]][i] += int(r[k])
for p, (a, e) in {"2007-12": (86380, 243308), "2008-06": (90219, 254481), "2008-12": (97015, 274741), "2011-06": (151298, 418923), "2012-06": (223437, 564721), "2013-06": (270288, 660935), "2014-06": (311876, 756072), "2014-12": (333042, 803928), "2015-06": (346668, 833402), "2015-12": (356718, 855498)}.items(): assert (A[p][0], A[p][2]) == (a, e), p
print("ANSEJ : 11 dates ; en juin 2009, le bulletin imprime 289 188 emplois, la somme des wilayas donne", A["2009-06"][2])
G = lire("angem_48.csv"); T = lambda p: sum(int(r["total"]) for r in G if r["periode"] == p); assert (T("2013-12"), T("2014-12"), T("2019-12")) == (562310, 679852, 919985)
N = lire("cnac_48.csv"); assert [sum(int(r["projets"]) for r in N if r["periode"] == p) for p in ("2012-06", "2013-06")] == [55311, 84164]
I = lire("industrie_2014.csv"); assert len(I) == 48; print("ANGEM et CNAC : totaux retrouvés. Industrie 2014 : production totale", sum(int(r["production_mda"]) for r in I), "millions de dinars")
