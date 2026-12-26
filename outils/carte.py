"""Fabrique js/carte.json, la carte de l'accueil, depuis donnees/algerie et les terres émergées de Natural Earth.
   python outils/carte.py CHEMIN/land.geojson        Demande geopandas et topojson."""
import json, sys
from pathlib import Path
import geopandas as gpd, pandas as pd, topojson
from shapely.geometry import box
R = Path(__file__).parent.parent
PROJ = "+proj=laea +lat_0=28 +lon_0=3 +units=m +ellps=WGS84"
K = 2000.0                                   # 1 unité du dessin = 2 km

def chemin(g, dec=1):
    s = []
    for p in getattr(g, "geoms", [g]):
        for a in [p.exterior, *p.interiors]:
            pts = [(round(x / K, dec), round(-y / K, dec)) for x, y in a.coords[:-1]]
            s.append("M" + "L".join(f"{x:g} {y:g}" for x, y in pts) + "Z")
    return "".join(s)

def main(terres):
    d = gpd.read_file(R / "donnees/algerie/wilayas_48.geojson").to_crs(PROJ)
    e = pd.read_csv(R / "donnees/algerie/contiguite_48.csv", dtype={"code_i": str, "code_j": str})
    s = topojson.Topology(d, prequantize=False, toposimplify=1800).to_gdf().set_crs(PROJ, allow_override=True)
    s["geometry"] = s.buffer(0); assert len(s) == 48 and not s.is_empty.any()
    pays = s.union_all().buffer(2500).buffer(-2500)
    cadre = box(-2.6e6, -1.35e6, 2.3e6, 1.55e6)
    t = gpd.read_file(terres).clip(box(-40, 5, 45, 55)).to_crs(PROJ).clip(cadre)
    t = t.union_all().simplify(5000)
    pol = [p for p in getattr(t, "geoms", [t]) if p.area > 2e8]
    from shapely.geometry import MultiPolygon
    v = {c: [] for c in d.code}
    for a, b in zip(e.code_i, e.code_j): v[a].append(b); v[b].append(a)
    rang = {c: i for i, c in enumerate(s.code)}
    o = {"terres": chemin(MultiPolygon(pol), 0), "pays": chemin(pays),
         "wilayas": [{"c": c, "n": n, "d": chemin(g), "x": round(g.representative_point().x / K, 1), "y": round(-g.representative_point().y / K, 1),
                      "v": sorted(rang[k] for k in v[c])} for c, n, g in zip(s.code, s.wilaya, s.geometry)]}
    o["boite"] = [round(x) for x in (d.total_bounds[0] / K, -d.total_bounds[3] / K, d.total_bounds[2] / K, -d.total_bounds[1] / K)]
    p = R / "js/carte.json"; p.write_text(json.dumps(o, ensure_ascii=False, separators=(",", ":")), encoding="utf8")
    print(p.stat().st_size, o["boite"])
main(sys.argv[1])
