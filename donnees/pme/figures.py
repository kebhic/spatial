"""Figure et données de l'atlas des PME.   python donnees/pme/figures.py      Demande numpy."""
import csv, importlib.util, json, sys
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(R / "outils"))
s = importlib.util.spec_from_file_location("f03", R / "volumes/ECO2/figures/03.py"); f = importlib.util.module_from_spec(s); s.loader.exec_module(f)
from figures import T, INK, INK2, SEQ, ecrire
L = lambda p: list(csv.DictReader(open(R / "donnees" / p, encoding="utf8"))); B = L("algerie/wilayas_2008.csv"); cd = [r["code"] for r in B]; pop = np.array([int(r["population"]) for r in B])
Y = {}
for r in L("pme/pme_48.csv"):
    if r["periode"].endswith("12"): Y.setdefault(r["periode"][:4], np.zeros(48))[cd.index(r["code"])] = int(r["pme"])
ind = {r["code"]: r for r in L("pme/industrie_2014.csv")}
(R / "js/pme.json").write_text(json.dumps({"an": [int(a) for a in sorted(Y)], "pop": pop.tolist(), "pme": [Y[a].astype(int).tolist() for a in sorted(Y)], "va": [int(ind[c]["valeur_ajoutee_mda"]) for c in cd], "emp": [int(ind[c]["emploi"]) for c in cd]}, separators=(",", ":")), encoding="utf8")
C = f.CARTE; assert [w["c"] for w in C["wilayas"]] == cd; x0, y0, x1, y1 = C["boite"]; k = 300 / (y1 - y0); o = []; g = 100 * np.log(Y["2022"] / Y["2003"]) / 19
for q, (t, v, bo, un) in enumerate((("2003", 1000 * Y["2003"] / pop, (5, 10, 20, 30), 1), ("2022", 1000 * Y["2022"] / pop, (5, 10, 20, 30), 1), ("Croissance par an", g, (5, 6, 7, 8), 0))):
    U = 14 + q * 325; o.append(T(U, 26, t, 18, g=700) + T(U, 48, "PME pour 1 000 habitants" if un else "de 2003 à 2022, en %", 15, INK2) + f'<g transform="translate({U-x0*k:.1f} {62-y0*k:.1f}) scale({k:.4f})">')
    for w, z in zip(C["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{SEQ[sum(z >= b for b in bo)]}" stroke="#5F7770" stroke-width="1.5"/>')
    o.append("</g>")
for U, l in ((14, ("< 5", "5 à 10", "10 à 20", "20 à 30", "30 et +")), (664, ("< 5", "5 à 6", "6 à 7", "7 à 8", "8 et +"))):
    for i, t in enumerate(l): d = 92 if U < 100 else 62; o.append(f'<rect x="{U+i*d}" y="380" width="18" height="16" fill="{SEQ[i]}" stroke="#5F7770"/>' + T(U + 22 + i * d, 393, t, 14, INK2))
ecrire("atlas-pme", 990, 410, o, "PME pour 1 000 habitants en 2003 et en 2022, et croissance annuelle moyenne, par wilaya")
