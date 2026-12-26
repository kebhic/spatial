"""Distances par la route et liaisons aériennes entre les 48 wilayas.
   python donnees/algerie/preparer_routes.py CHEMIN/ne_10m_roads.geojson CHEMIN/airports.dat CHEMIN/routes.dat
   Routes : Natural Earth, 1/10 000 000, domaine public. Avions : OpenFlights, état de juin 2014, ODbL 1.0.
   Demande numpy, shapely et networkx. Écrit routes_48.csv, liaisons_aeriennes_2014.csv et js/eco2-05.json."""
import csv, json, math, sys
from pathlib import Path
import networkx as nx
from shapely.geometry import Point, shape
from shapely.ops import unary_union
ICI = Path(__file__).resolve().parent
COUPURE = 3.0                                # km : deux bouts de route plus proches que cela sont raccordés

def km(a, b):
    l1, p1, l2, p2 = map(math.radians, (*a, *b))
    h = math.sin((p2 - p1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin((l2 - l1) / 2) ** 2
    return 2 * 6371 * math.asin(min(1, math.sqrt(h)))
def plan(p):                                 # projection de js/carte.json, 1 unité = 2 km
    l, f, c = math.radians(p[0] - 3), math.radians(p[1]), math.radians(28)
    k = math.sqrt(2 / (1 + math.sin(c) * math.sin(f) + math.cos(c) * math.cos(f) * math.cos(l))) * 6371 / 2
    return round(k * math.cos(f) * math.sin(l), 1), round(-k * (math.cos(c) * math.sin(f) - math.sin(c) * math.cos(f) * math.cos(l)), 1)

wil = [(f["properties"]["code"], shape(f["geometry"]).buffer(0)) for f in json.load(open(ICI / "wilayas_48.geojson", encoding="utf8"))["features"]]
pts = list(csv.DictReader(open(ICI / "points_48.csv", encoding="utf8"))); Q = [(float(p["lon_ville"]), float(p["lat_ville"])) for p in pts]; n = len(Q)

# 1. Le réseau : tronçons situés en Algérie, coupés à chaque croisement
pays = unary_union([g for _, g in wil]).buffer(0.05)
L = [shape(f["geometry"]) for f in json.load(open(sys.argv[1]))["features"] if f["geometry"] and f["properties"]["type"] != "Ferry Route"]
G = nx.Graph()
for l in unary_union([g.intersection(pays) for g in L if g.intersects(pays)]).geoms:
    c = [(round(x, 5), round(y, 5)) for x, y in l.coords]
    for a, b in zip(c, c[1:]):
        if a != b: G.add_edge(a, b, km=km(a, b))
G = G.subgraph(max(nx.connected_components(G), key=len)).copy()

# 2. Les coupures : un bout de route à moins de 3 km d'une autre route qu'il n'atteint pas en 30 km
J = set()
for v in [v for v in G if G.degree(v) == 1]:
    pres = nx.single_source_dijkstra_path_length(G, v, cutoff=30, weight="km")
    c = [(km(v, u), u) for u in G if u not in pres and km(v, u) < COUPURE]
    if c: J.add(tuple(sorted((v, min(c)[1]))))
for a, b in sorted(J): G.add_edge(a, b, km=km(a, b)); print("raccord %.1f km" % km(a, b), a, b)

# 3. Chaque chef-lieu rejoint la route la plus proche, en ligne droite
acces = []
for i, q in enumerate(Q):
    c, best = math.cos(math.radians(q[1])), None
    for a, b in G.edges():
        if isinstance(a[0], str) or isinstance(b[0], str) or abs(a[0] - q[0]) > 1 or abs(a[1] - q[1]) > 1: continue
        ax, ay, dx, dy = (a[0] - q[0]) * c, a[1] - q[1], (b[0] - a[0]) * c, b[1] - a[1]
        t = max(0, min(1, -(ax * dx + ay * dy) / (dx * dx + dy * dy))); d = math.hypot(ax + t * dx, ay + t * dy)
        if best is None or d < best[0]: best = (d, a, b, t)
    _, a, b, t = best; z = a if t == 0 else b if t == 1 else (a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]))
    if z not in (a, b): G.remove_edge(a, b); G.add_edge(a, z, km=km(a, z)); G.add_edge(z, b, km=km(z, b))
    G.add_edge(("v", i), z, km=km(q, z)); acces.append(km(q, z))
print("chefs-lieux à plus de 5 km d'une route du fichier :", [(pts[i]["wilaya"], round(d, 1)) for i, d in enumerate(acces) if d > 5])

# 4. Les plus courts chemins
D = []
for i in range(n): l = nx.single_source_dijkstra_path_length(G, ("v", i), weight="km"); D.append([l[("v", j)] for j in range(n)])
with open(ICI / "routes_48.csv", "w", newline="", encoding="utf8") as h:
    e = csv.writer(h, lineterminator="\n"); e.writerow(["code_i", "code_j", "km_vol", "km_route"])
    for i in range(n):
        for j in range(i + 1, n): e.writerow([pts[i]["code"], pts[j]["code"], f"{km(Q[i], Q[j]):.1f}", f"{D[i][j]:.1f}"])

# 5. Le même réseau, allégé pour l'atelier : on ne garde que les croisements et les chefs-lieux
P = lambda v: Q[v[1]] if v[0] == "v" else v
garde = [("v", i) for i in range(n)] + sorted(v for v in G if v[0] != "v" and G.degree(v) != 2); num = {v: i for i, v in enumerate(garde)}; A = {}
def alleger(c):                              # Douglas et Peucker, tolérance d'une unité
    if len(c) < 3: return c
    (x1, y1), (x2, y2) = c[0], c[-1]; L = math.hypot(x2 - x1, y2 - y1) or 1e-9
    m, k = max((abs((x2 - x1) * (y1 - y) - (x1 - x) * (y2 - y1)) / L if L > 1e-6 else math.hypot(x - x1, y - y1), i) for i, (x, y) in enumerate(c[1:-1], 1))
    return [c[0], c[-1]] if m < 1 else alleger(c[:k + 1])[:-1] + alleger(c[k:])
for v in garde:
    for u in G[v]:
        c, s = [v, u], G[v][u]["km"]
        while c[-1] not in num: w = next(x for x in G[c[-1]] if x != c[-2]); s += G[c[-1]][w]["km"]; c.append(w)
        a, b = num[v], num[c[-1]]
        if a < b and (( a, b) not in A or s < A[a, b][0]): A[a, b] = (s, c)
E = [[a, b, round(s, 1), "M" + "L".join(f"{x:g} {y:g}" for x, y in alleger([plan(P(v)) for v in c]))] for (a, b), (s, c) in sorted(A.items())]
(ICI.parent.parent / "js/eco2-05.json").write_text(json.dumps({"n": [p["wilaya"] for p in pts], "p": [plan(P(v)) for v in garde[:n]], "q": Q, "e": E}, ensure_ascii=False, separators=(",", ":")), encoding="utf8")
print(len(garde), "nœuds et", len(E), "tronçons dans l'atelier")

# 6. Les liaisons aériennes, d'aéroport à aéroport, ramenées aux wilayas ; une seule direction suffit
W = {}
for r in csv.reader(open(sys.argv[2], encoding="utf8")):
    if r[3] == "Algeria":
        q = Point(float(r[7]), float(r[6])); W[r[4]] = min(wil, key=lambda w: w[1].distance(q))[0] if r[4] != "AAE" else "23"
V = {tuple(sorted((W[r[2]], W[r[4]]))) for r in csv.reader(open(sys.argv[3], encoding="utf8")) if r[2] in W and r[4] in W and W[r[2]] != W[r[4]]}
with open(ICI / "liaisons_aeriennes_2014.csv", "w", newline="", encoding="utf8") as h:
    e = csv.writer(h, lineterminator="\n"); e.writerow(["code_i", "code_j"]); e.writerows(sorted(V))
print(len(V), "paires de wilayas reliées par avion")
