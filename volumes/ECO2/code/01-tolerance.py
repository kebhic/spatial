"""ECO2, chapitre 1 : une carte mal ajustée perd ses voisins. Expérience sur les 48 wilayas.
   Demande geopandas.   python volumes/ECO2/code/01-tolerance.py"""
import itertools
import geopandas as gpd
d = gpd.read_file("donnees/algerie/wilayas_48.geojson").to_crs("+proj=laea +lat_0=28 +lon_0=3 +units=m +ellps=WGS84")
def liens(g, tol):
    b = g.buffer(tol / 2) if tol else g
    return {(i, j) for i, j in itertools.combinations(range(len(b)), 2) if b.iloc[i].intersects(b.iloc[j])}
vrais, abimee = liens(d.geometry, 0), d.geometry.buffer(-50)      # chaque limite reculée de 50 m : 100 m de vide
print("carte d'origine :", len(vrais), "liens")
for tol in (0, 50, 110, 1000, 5000, 10000, 20000):
    l = liens(abimee, tol); print(f"tolérance {tol:>6} m : {len(l):4d} liens, {len(vrais - l):4d} perdus, {len(l - vrais):3d} faux")
