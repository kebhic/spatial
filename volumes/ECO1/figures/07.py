"""Figures du chapitre 7 d'ECO1 et données de son atelier.   python volumes/ECO1/figures/07.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI / "01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
from figures import SEQ
VERT, BLEU = "#1F6B46", "#2F6FA8"
def cartes(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 330 / (y1 - y0); o = []
    for q, (t, u, v, B, l) in enumerate((("Projets de l'ANSEJ, 2011 à 2013", "pour 1 000 habitants", g["x"], (2.5, 3.5, 4.5, 6), ("< 2,5", "2,5 à 3,5", "3,5 à 4,5", "4,5 à 6", "6 et +")), ("Croissance des PME, 2010 à 2014", "en % par an", g["apr"], (5, 6, 7, 8), ("< 5", "5 à 6", "6 à 7", "7 à 8", "8 et +")))):
        U = 16 + q * 440; o.append(T(U, 26, t, 18, g=700) + T(U, 48, u, 15, INK2) + f'<g transform="translate({U-x0*k:.1f} {62-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{SEQ[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
        for i, t in enumerate(l): o.append(f'<rect x="{U+i*(88 if q == 0 else 70)}" y="410" width="18" height="16" fill="{SEQ[i]}" stroke="#5F7770"/>' + T(U + 22 + i * (88 if q == 0 else 70), 423, t, 14, INK2))
    ecrire("eco1-ansej", 890, 440, o, "Projets de l'ANSEJ et croissance des PME par wilaya")
def reponses(g):
    o = []; L = (("densité fin 2014", "Densité fin 2014", ORA), ("densité fin 2003", "Densité fin 2003, huit ans avant", ORA), ("croissance 2003-2010 (avant)", "Croissance avant (2003 à 2010)", BLEU), ("croissance 2010-2014 (après)", "Croissance après (2010 à 2014)", BLEU), ("double différence", "Après moins avant", VERT)); X = lambda v: 330 + (v + 1) / 4 * 470
    for v in (-1, 0, 1, 2, 3): o.append(f'<path d="M{X(v)} 40V292" stroke="{INK if v == 0 else FIL}" stroke-width="{1.5 if v == 0 else .8}"/>' + T(X(v), 314, str(v).replace("-", "−"), 15, INK2, "middle"))
    for i, (k, t, c) in enumerate(L):
        y = 66 + i * 48; b, e, b2, e2 = g["RES"][k]; o.append(T(312, y + 5, t, 16, INK, "end", 700))
        for d, m, n, p in ((-8, b, e, 1), (9, b2, e2, 0)): o.append(f'<path d="M{X(m-2.01*n):.1f} {y+d}H{X(m+2.01*n):.1f}" stroke="{c}" stroke-width="{4 if p else 2}"/><circle cx="{X(m):.1f}" cy="{y+d}" r="6.5" fill="{c if p else FOND}" stroke="{c}" stroke-width="2.4"/>')
    o += [f'<circle cx="340" cy="20" r="6.5" fill="{INK2}"/>', T(354, 25, "48 wilayas", 15, INK2), f'<circle cx="462" cy="20" r="6.5" fill="{FOND}" stroke="{INK2}" stroke-width="2.4"/>', T(476, 25, "sans Saïda", 15, INK2), T(565, 338, "pente des projets de l'ANSEJ, avec son intervalle à 95 %", 15, INK2, "middle")]
    ecrire("eco1-reponses", 830, 350, o, "La même variable, cinq résultats différents selon ce que l'on explique")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/07.py"))
    cartes(g); reponses(g); d = lambda v: [round(float(q), 3) for q in v]
    (R / "js/eco1-07.json").write_text(json.dumps({"x": d(g["x"]), "projets": d(g["proj"]), "pme": d(g["P"]["2014-12"]), "n14": d(g["dens"](2014)), "n03": d(g["dens"](2003)), "avant": d(g["avt"]), "apres": d(g["apr"]), "dd": d(g["apr"] - g["avt"])}, separators=(",", ":")), encoding="utf8")
