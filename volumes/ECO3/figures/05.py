"""Figures du chapitre 5 d'ECO3 et données de son atelier.   python volumes/ECO3/figures/05.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.ORA, a.ecrire, a.fr
from figures import SEQ
VERT, BLEU = "#1F6B46", "#2F6FA8"
def choc(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 330 / (y1 - y0); o = []; B = (1, 5, 10, 20); j = [w["n"] for w in f.CARTE["wilayas"]].index("Djelfa")
    for q, (m, t) in enumerate((("SMA", "SMA : le choc s'arrête"), ("SEM", "SEM : le choc continue"))):
        v = 100 * np.linalg.inv(g["filtre"](g["W"], g["ETUDE"]["pme"][m]["l"], m))[:, j]; U = 16 + q * 440; o.append(T(U, 26, t, 18, g=700) + f'<g transform="translate({U-x0*k:.1f} {42-y0*k:.1f}) scale({k:.4f})">')
        for i, (w, z) in enumerate(zip(f.CARTE["wilayas"], v)): o.append(f'<path d="{w["d"]}" fill="{ORA if i == j else SEQ[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
    for i, t in enumerate(("moins de 1", "1 à 5", "5 à 10", "10 à 20", "20 et plus")): o.append(f'<rect x="{16+i*140}" y="390" width="22" height="16" fill="{SEQ[i]}" stroke="#5F7770"/>' + T(44 + i * 140, 403, t, 15, INK2))
    o.append(f'<rect x="726" y="390" width="22" height="16" fill="{ORA}" stroke="#5F7770"/>' + T(754, 403, "Djelfa", 15, INK2)); ecrire("eco3-choc", 850, 420, o, "Portée d'un choc de 100 à Djelfa, selon le SMA et le SEM")
def pas(g):
    E = g["ETUDE"]["pme"]; o = []; Y = lambda v: 190 - v * 260
    for v in (-.4, -.2, 0, .2, .4): o.append(f'<path d="M80 {Y(v):.0f}H800" stroke="{INK if v == 0 else FIL}" stroke-width="{1.4 if v == 0 else .8}"/>' + T(68, Y(v) + 5, fr(v, 1), 15, INK2, "end"))
    for i in range(5):
        x = 150 + i * 140; o.append(T(x, 326, f"{i+1} frontière" + ("s" if i else ""), 16, INK, "middle", 700))
        for d, c, m in ((-26, BLEU, "SMA"), (26, VERT, "SEM")): lo, hi = E[m]["bande"][:, i]; o.append(f'<rect x="{x+d-13}" y="{Y(hi):.1f}" width="26" height="{Y(lo)-Y(hi):.1f}" fill="{c}" opacity=".32"/><path d="M{x+d-13} {Y(E[m]["cor"][i]):.1f}h26" stroke="{c}" stroke-width="4"/>')
        o.append(f'<circle cx="{x}" cy="{Y(E["cor"][i]):.1f}" r="8" fill="{ORA}"/>')
    for x, c, t in ((90, ORA, "observé"), (230, BLEU, "attendu si SMA"), (430, VERT, "attendu si SEM")): o.append(f'<rect x="{x}" y="344" width="18" height="14" fill="{c}"/>' + T(x + 26, 357, t, 15, INK2))
    ecrire("eco3-pas", 830, 372, o, "Ressemblance des résidus selon le nombre de frontières, observée et attendue selon le SMA et le SEM")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/05.py"))
    choc(g); pas(g); (R / "js/eco3-05.json").write_text(json.dumps({"v": [np.flatnonzero(l).tolist() for l in g["C"]]}, separators=(",", ":")), encoding="utf8")
