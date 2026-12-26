"""Figures du chapitre 6 d'ECO3 et données de son atelier.   python volumes/ECO3/figures/06.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.ORA, a.ecrire, a.fr
from figures import SEQ
VERT, BLEU = "#1F6B46", "#2F6FA8"
def profil(g):
    o = []
    for q, (n, t) in enumerate((("pme", "Densité de PME"), ("ind", "Emploi industriel"))):
        z, ok = g["PROFIL"][n]; U = 60 + q * 410; X = lambda r: U + (r + .8) * 200; Y = lambda v: 60 - v * 84; r = z[ok, 0]
        o.append(T(U, 26, t, 18, g=700) + f'<rect x="{X(r[0]):.0f}" y="44" width="{X(r[-1])-X(r[0]):.0f}" height="286" fill="#E3EFE0"/>')
        for v in (0, -1, -2, -3): o.append(f'<path d="M{U} {Y(v)}H{U+320}" stroke="{INK if v == 0 else FIL}" stroke-width="{1.3 if v == 0 else .8}"/>' + T(U - 8, Y(v) + 5, fr(v, 0), 15, INK2, "end"))
        for v in (-.8, -.4, 0, .4, .8): o.append(T(X(v), 350, fr(v, 1), 15, INK2, "middle"))
        for c, col, w in ((3, BLEU, 3), (4, "#6FA878", 3), (5, ORA, 4)): m = z[:, c] > -3.2; o.append('<path fill="none" stroke="%s" stroke-width="%s" d="M%s"/>' % (col, w, "L".join(f"{X(x):.1f} {Y(y):.1f}" for x, y in zip(z[m, 0], z[m, c]))))
    o.append(T(425, 374, "valeur imposée à ρ (zone claire : valeurs compatibles avec les données)", 15, INK2, "middle"))
    for x, c, t in ((150, BLEU, "effet direct"), (330, "#6FA878", "effet indirect"), (530, ORA, "effet total")): o.append(f'<rect x="{x}" y="390" width="18" height="14" fill="{c}"/>' + T(x + 26, 403, t, 15, INK2))
    ecrire("eco3-profil", 850, 416, o, "Effets de l'analphabétisme selon la valeur imposée à rho")
def politique(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 350 / (y1 - y0); o = []; B = (1, 5, 15, 25); P, dix = g["P"], set(int(i) for i in g["dix"]); U = 30
    o.append(f'<g transform="translate({U-x0*k:.1f} {20-y0*k:.1f}) scale({k:.4f})">')
    for i, (w, z) in enumerate(zip(f.CARTE["wilayas"], P)): o.append(f'<path d="{w["d"]}" fill="{SEQ[sum(z >= b for b in B)]}" stroke="{ORA if i in dix else "#5F7770"}" stroke-width="{4 if i in dix else 1.2}"/>')
    for i, (w, z) in enumerate(zip(f.CARTE["wilayas"], P)):
        if i in dix: o.append(f'<path d="{w["d"]}" fill="none" stroke="{ORA}" stroke-width="5"/>')
    o.append("</g>" + T(480, 70, "Écart de densité de PME", 17, INK, g=700))
    for i, t in enumerate(("moins de 1 %", "1 à 5 %", "5 à 15 %", "15 à 25 %", "25 % et plus")): o.append(f'<rect x="480" y="{92+i*30}" width="24" height="18" fill="{SEQ[i]}" stroke="#5F7770"/>' + T(514, 107 + i * 30, t, 16, INK2))
    o.append(f'<rect x="480" y="252" width="24" height="18" fill="none" stroke="{ORA}" stroke-width="3"/>' + T(514, 267, "wilaya aidée", 16, INK2)); ecrire("eco3-politique", 720, 386, o, "Écart de densité de PME associé à cinq points d'analphabétisme en moins dans dix wilayas")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/06.py"))
    profil(g); politique(g); (R / "js/eco3-06.json").write_text(json.dumps({"v": [np.flatnonzero(l).tolist() for l in g["C"]]}, separators=(",", ":")), encoding="utf8")
