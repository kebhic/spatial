"""Deux points par wilaya : le chef-lieu (GeoNames) et le centre de gravité (calculé).
   python donnees/algerie/preparer_points.py CHEMIN/cities.json        Demande geopandas.
   cities.json vient du paquet npm du même nom, extrait de GeoNames, licence CC BY 4.0."""
import csv, json, re, sys, unicodedata
from pathlib import Path
import geopandas as gpd
from shapely.geometry import Point
ICI = Path(__file__).parent
PROJ = "+proj=laea +lat_0=28 +lon_0=3 +units=m +ellps=WGS84"
AUTRE = {"alger": "algiers", "boumerdes": "boumerdas", "tamanrasset": "tamanghasset", "tipaza": "tipasa"}   # graphies de GeoNames
def cle(s): return re.sub("[^a-z]", "", unicodedata.normalize("NFD", s).lower())
villes = [c for c in json.load(open(sys.argv[1], encoding="utf8")) if c["country"] == "DZ"]
w = gpd.read_file(ICI / "wilayas_48.geojson")
centres = w.to_crs(PROJ).centroid.to_crs(4326)
lignes = []
for (_, r), c in zip(w.iterrows(), centres):
    k = cle(r.wilaya); zone = r.geometry.buffer(0.02)
    v = [x for x in villes if cle(x["name"]) in (k, AUTRE.get(k)) and zone.contains(Point(float(x["lng"]), float(x["lat"])))]
    if len(v) != 1: sys.exit(f"{r.wilaya} : {len(v)} ville(s) trouvée(s)")
    lignes.append([r.code, r.wilaya, f'{float(v[0]["lng"]):.5f}', f'{float(v[0]["lat"]):.5f}', f"{c.x:.5f}", f"{c.y:.5f}"])
with open(ICI / "points_48.csv", "w", newline="", encoding="utf8") as h:
    e = csv.writer(h, lineterminator="\n"); e.writerow(["code", "wilaya", "lon_ville", "lat_ville", "lon_centre", "lat_centre"]); e.writerows(lignes)
print(len(lignes), "wilayas")
