"""ECO2, chapitre 1 : qui est voisin de qui ? Tour, reine et ordres supérieurs, sans bibliothèque spatiale.
   Depuis la racine du dépôt :  python volumes/ECO2/code/01.py"""
import csv
from collections import Counter, deque

def grille(r, c, regle):
    """Voisins de chaque case d'une grille r x c. regle : 'tour' ou 'reine'."""
    v = {}
    for i in range(r):
        for j in range(c):
            v[i, j] = {(a, b) for a in range(r) for b in range(c)
                       if (abs(a - i) + abs(b - j) == 1 if regle == "tour" else max(abs(a - i), abs(b - j)) == 1)}
    return v

def depuis_liens(liens):
    v = {}
    for a, b in liens:
        v.setdefault(a, set()).add(b); v.setdefault(b, set()).add(a)
    return v

def ordres(v, depart):
    """Ordre de chaque territoire vu de `depart` : on avance d'un voisin à la fois."""
    o, file = {depart: 0}, deque([depart])
    while file:
        i = file.popleft()
        for j in sorted(v[i]):
            if j not in o:
                o[j] = o[i] + 1; file.append(j)
    return o

def par_ordre(v, depart):
    c = Counter(ordres(v, depart).values())
    return [c[k] for k in range(1, max(c) + 1)]

print("1. Grille 3 x 3")
for regle in ("tour", "reine"):
    v = grille(3, 3, regle); s = sum(map(len, v.values()))
    print(f"{regle:<5} coin {len(v[0, 0])}, bord {len(v[0, 1])}, centre {len(v[1, 1])}, total {s}, liens {s // 2}, moyenne {s / 9:.2f}")

print("\n2. Centre d'une grille 7 x 7 : nombre de cases par ordre")
for regle in ("tour", "reine"): print(regle, par_ordre(grille(7, 7, regle), (3, 3))[:3])

print("\n3. Six wilayas")
six = depuis_liens([("Béjaïa", "Bouira"), ("Béjaïa", "Tizi Ouzou"), ("Béjaïa", "Jijel"), ("Béjaïa", "Sétif"), ("Béjaïa", "B. B. Arreridj"),
                    ("Bouira", "Tizi Ouzou"), ("Bouira", "B. B. Arreridj"), ("Jijel", "Sétif"), ("Sétif", "B. B. Arreridj")])
print("depuis Tizi Ouzou :", ordres(six, "Tizi Ouzou"))

print("\n4. Les 48 wilayas")
D = "donnees/algerie/"
t = {r["code"]: r for r in csv.DictReader(open(D + "wilayas_2008.csv", encoding="utf8"))}
v = depuis_liens([(r["code_i"], r["code_j"]) for r in csv.DictReader(open(D + "contiguite_48.csv", encoding="utf8"))])
n, liens = len(v), sum(map(len, v.values())) // 2
print(f"{n} wilayas, {liens} liens, moyenne {2 * liens / n:.3f}, borne 3n - 6 = {3 * n - 6}")
print("wilayas par nombre de voisines :", dict(sorted(Counter(map(len, v.values())).items())))
for c, nom in (("06", "Béjaïa"), ("16", "Alger"), ("11", "Tamanrasset")): print(f"{nom:<12} par ordre : {par_ordre(v, c)}")
O = {c: ordres(v, c) for c in v}
print("plus grand ordre :", max(max(o.values()) for o in O.values()))

print("\n5. Écart moyen du taux d'analphabétisme selon l'ordre")
y = {c: float(r["analphabetisme"]) for c, r in t.items()}; e = {}
for a in v:
    for b in v:
        if a < b: e.setdefault(O[a][b], []).append(abs(y[a] - y[b]))
for k in sorted(e): print(f"ordre {k} : {len(e[k]):4d} paires, écart moyen {sum(e[k]) / len(e[k]):.2f} points")
