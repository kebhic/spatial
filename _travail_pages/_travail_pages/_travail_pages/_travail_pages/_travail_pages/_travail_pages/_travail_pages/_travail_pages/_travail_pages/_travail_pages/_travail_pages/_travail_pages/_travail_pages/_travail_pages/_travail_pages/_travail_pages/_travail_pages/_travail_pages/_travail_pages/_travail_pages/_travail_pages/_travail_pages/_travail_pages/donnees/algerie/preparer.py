"""Prépare les données territoriales de l'Algérie à partir du fichier geoBoundaries.
   python donnees/algerie/preparer.py CHEMIN/geoBoundaries-DZA-ADM1_simplified.geojson
Produit : wilayas_48.geojson (limites, code, nom) et contiguite_48.csv (une ligne par frontière commune).
Demande geopandas et libpysal."""
import re, sys, unicodedata
from pathlib import Path
import geopandas as gpd, pandas as pd
from libpysal.weights import Queen, Rook

ICI = Path(__file__).parent
PROJ = "+proj=laea +lat_0=28 +lon_0=3 +units=m +ellps=WGS84"   # équivalente, centrée sur l'Algérie

# Noms en usage, avec accents ; le fichier de 2008 en omet plusieurs.
NOMS = {"02": "Chlef", "06": "Béjaïa", "08": "Béchar", "10": "Bouira", "12": "Tébessa", "13": "Tlemcen", "19": "Sétif", "20": "Saïda",
        "22": "Sidi Bel Abbès", "26": "Médéa", "28": "M'Sila", "35": "Boumerdès", "44": "Aïn Defla", "45": "Naâma", "46": "Aïn Témouchent", "47": "Ghardaïa"}

def cle(s):
    s = re.sub("[^a-z]", "", unicodedata.normalize("NFD", s).lower())
    return {"algiers": "alger"}.get(s, s)

def main(source):
    carte = gpd.read_file(source)
    table = pd.read_csv(ICI / "wilayas_2008.csv", dtype={"code": str})
    carte["cle"], table["cle"] = carte.shapeName.map(cle), table.wilaya.map(cle)
    if set(carte.cle) != set(table.cle):
        sys.exit(f"Noms sans correspondance : {set(carte.cle) ^ set(table.cle)}")
    d = carte[["cle", "geometry"]].merge(table[["cle", "code", "wilaya"]], on="cle", validate="1:1")
    d = d.sort_values("code").reset_index(drop=True)[["code", "wilaya", "geometry"]]
    d["wilaya"] = [NOMS.get(c, n) for c, n in zip(d.code, d.wilaya)]
    d.to_file(ICI / "wilayas_48.geojson", driver="GeoJSON", COORDINATE_PRECISION=5)
    plan = d.to_crs(PROJ)
    w, tour = Queen.from_dataframe(plan, use_index=False), Rook.from_dataframe(plan, use_index=False)
    assert {i: set(v) for i, v in w.neighbors.items()} == {i: set(v) for i, v in tour.neighbors.items()}, "la reine et la tour diffèrent"
    assert w.n_components == 1 and not w.islands
    lignes = []
    for i, vs in w.neighbors.items():
        for j in vs:
            if i < j:
                km = plan.boundary[i].intersection(plan.boundary[j]).length / 1000
                lignes.append((d.code[i], d.code[j], d.wilaya[i], d.wilaya[j], round(km, 1)))
    e = pd.DataFrame(lignes, columns=["code_i", "code_j", "wilaya_i", "wilaya_j", "frontiere_km"]).sort_values(["code_i", "code_j"])
    e.to_csv(ICI / "contiguite_48.csv", index=False)
    print(f"{len(d)} wilayas, {len(e)} frontières communes, {plan.area.sum()/1e6:,.0f} km²")

if __name__ == "__main__":
    main(sys.argv[1])
