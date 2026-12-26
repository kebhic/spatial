"""Figures et données de l'atlas de l'eau.   python donnees/eau/figures.py      Demande numpy."""
import contextlib, importlib.util, io, json, runpy, sys
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(R / "outils"))
s = importlib.util.spec_from_file_location("f03", R / "volumes/ECO2/figures/03.py"); f = importlib.util.module_from_spec(s); s.loader.exec_module(f)
from figures import T, INK, INK2, FIL, SEQ, ORA, ecrire
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(R / "donnees/eau/controler.py"))
D, S, pop, H, t, x, y, b, nom, cd, e = (g[k] for k in "D S pop H t x y b nom cd e".split()); assert [w["c"] for w in f.CARTE["wilayas"]] == cd
(R / "js/eau.json").write_text(json.dumps({"pop": pop.astype(int).tolist(), "d": (D / 1000).round(1).tolist(), "s": (S / 1000).round(1).tolist()}, separators=(",", ":")), encoding="utf8")
x0, y0, x1, y1 = f.CARTE["boite"]; k = 330 / (y1 - y0); o = []; fr = lambda v, n=0: f"{v:.{n}f}".replace(".", ",").replace("-", "−")
def carte(U, titre, sous, v, B, P):
    o.append(T(U, 26, titre, 18, g=700) + T(U, 48, sous, 15, INK2) + f'<g transform="translate({U-x0*k:.1f} {62-y0*k:.1f}) scale({k:.4f})">')
    for w, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{P[sum(z >= q for q in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
    o.append("</g>")
def legende(U, l, P, pas):
    for i, z in enumerate(l): o.append(f'<rect x="{U+i*pas}" y="410" width="18" height="16" fill="{P[i]}" stroke="#5F7770"/>' + T(U + 22 + i * pas, 423, z, 14, INK2))
carte(16, "Dépense par habitant", "milliers de DA, cumul 2006 à 2017", H / 1000, (18, 25, 35, 50), SEQ); legende(16, ("< 18", "18 à 25", "25 à 35", "35 à 50", "50 et +"), SEQ, 84)
carte(456, "Part des crédits consommée", "en % de la dotation, 2006 à 2017", t, (50, 60, 70, 80), SEQ); legende(456, ("< 50", "50 à 60", "60 à 70", "70 à 80", "80 et +"), SEQ, 84); ecrire("atlas-eau", 890, 440, o, "Dépense publique pour l'eau par habitant et part des crédits consommée, par wilaya")
P5 = ["#C9500F", "#F2B48C", "#FFFFFF", "#A9D0A0", "#1F6B46"]; o = []; X = lambda v: 60 + (v - np.log(45000)) / (np.log(3.3e6) - np.log(45000)) * 370; Y = lambda v: 380 - (v - np.log(11000)) / (np.log(130000) - np.log(11000)) * 320
o.append(T(16, 26, "Moins on est nombreux, plus on dépense", 18, g=700) + T(16, 48, "DA par habitant, échelles logarithmiques", 15, INK2))
for v in (15000, 30000, 60000, 120000): o.append(f'<path d="M60 {Y(np.log(v)):.1f}H430" stroke="{FIL}"/>' + T(54, Y(np.log(v)) + 5, f"{v//1000} 000", 13, INK2, "end"))
for v, n in ((50000, "50 000"), (200000, "200 000"), (800000, "800 000"), (3000000, "3 millions")): o.append(T(X(np.log(v)), 400, n, 13, INK2, "middle"))
o.append(T(245, 422, "population en 2008", 14, INK2, "middle") + f'<path d="M{X(x.min()):.1f} {Y(np.polyval(b, x.min())):.1f}L{X(x.max()):.1f} {Y(np.polyval(b, x.max())):.1f}" stroke="{ORA}" stroke-width="3"/>')
for i in range(48): o.append(f'<circle cx="{X(x[i]):.1f}" cy="{Y(y[i]):.1f}" r="5" fill="#1F6B46" fill-opacity=".75"/>')
for n, dx, dy, an in (("Illizi", 10, 5, "start"), ("Alger", 0, -12, "middle"), ("Djelfa", 0, 20, "middle"), ("Annaba", 0, -11, "middle")): i = nom.index(n); o.append(T(X(x[i]) + dx, Y(y[i]) + dy, n, 14, INK, an, 700))
carte(476, "Une fois la population prise en compte", "écart à la droite, en %", 100 * (np.exp(e) - 1), (-25, -8, 8, 25), P5); legende(476, ("< −25", "−25 à −8", "−8 à 8", "8 à 25", "25 et +"), P5, 86); ecrire("eau-population", 920, 440, o, "Dépense par habitant et population ; écarts à la relation, par wilaya")
