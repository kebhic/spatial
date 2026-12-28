"""Figures du chapitre 5 d'ECO7.   python volumes/ECO7/figures/05.py      Demande numpy."""
import contextlib, importlib.util, io, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g03", ICI / "03.py"); q3 = importlib.util.module_from_spec(s); s.loader.exec_module(q3)
R, T, INK, INK2, FIL, FOND, ecrire, fr, fond, cadre, D5 = q3.R, q3.T, q3.INK, q3.INK2, q3.FIL, q3.FOND, q3.ecrire, q3.fr, q3.fond, q3.cadre, q3.D5; OR, BL, JA = "#C9500F", "#25717F", "#D9B24A"
def jardins(g):
    o = [T(14, 26, "Croissance de l'herbe", 17, g=700)]; Y = lambda z: 270 - z * 23
    o += [f'<path d="M50 {Y(z)}H440" stroke="{FIL}"/>' + T(42, Y(z) + 5, str(z), 14, INK2, "end") for z in (0, 3, 6, 9)]
    for i in range(4):
        x = 72 + i * 95; b = 0
        for v, c in ((1, JA), (2 * g["x4"][i], BL), (g["v4"][i], OR)):
            if v: o.append(f'<rect x="{x}" y="{Y(b+v):.1f}" width="62" height="{v*23:.1f}" fill="{c}" stroke="{FOND}" stroke-width="2"/>' + T(x + 31, Y(b + v / 2) + 6, fr(v, 0), 15, INK if c == JA else "#FFFFFF", "middle", 700)); b += v
        o.append(T(x + 31, 294, "ABCD"[i], 17, INK, "middle", 700))
    o += [f'<rect x="474" y="{88+i*42}" width="20" height="20" fill="{c}"/>' + T(504, 104 + i * 42, n, 16, INK) for i, (n, c) in enumerate((("l'eau des voisins (θ)", OR), ("sa propre eau (β)", BL), ("le soleil", JA)))]; ecrire("eco7-jardins", 700, 308, o, "Ce qui fait pousser l'herbe dans quatre jardins")
def horloge(g):
    o = []; X, Y = cadre(o, 74, 330, (-3.5, 3.5), (-.03, .15), (), (0, .05, .1, .15), "L'horloge", "PME mesurées… années après les crédits", "eau des voisines", 2); o.insert(0, f'<rect x="{X(-3.5)}" y="70" width="{X(-.5)-X(-3.5):.0f}" height="220" fill="#F3B08A" fill-opacity=".3"/>'); o.append(T(X(-2), 284, "avant : impossible", 14.5, "#A03F0A", "middle", 700))
    for k, q in g["HOR"].items(): b, z = q["b"][1], q["se"][1]; c = OR if k < 0 else BL; o.append(f'<path d="M{X(k):.1f} {Y(b-2.01*z):.1f}V{Y(b+2.01*z):.1f}" stroke="{c}" stroke-width="3"/><circle cx="{X(k):.1f}" cy="{Y(b):.1f}" r="6" fill="{c}" stroke="{FOND}"/>' + T(X(k), 312, "0" if k == 0 else ("+" if k > 0 else "") + fr(k, 0), 14, INK2, "middle"))
    X, Y = cadre(o, 520, 310, (-.5, 3.5), (-.03, .15), (), (0, .05, .1, .15), "Tenir compte du temps", "", "eau des voisines", 2)
    for i, (k, n) in enumerate((("base", ("wilaya", "et date")), ("zones", ("dates", "par zone")), ("tendances", ("pente par", "wilaya")), ("différences", ("variations", "annuelles")))): b, z = (q[1] for q in g["ROB"][k]); o.append(f'<path d="M{X(i):.1f} {Y(b-2.01*z):.1f}V{Y(b+2.01*z):.1f}" stroke="{BL}" stroke-width="3"/><circle cx="{X(i):.1f}" cy="{Y(b):.1f}" r="6" fill="{BL}" stroke="{FOND}"/>' + T(X(i) + (11 if i < 3 else -10), Y(b) + (-6 if i < 3 else 24), fr(b, 3), 14.5, INK, "start" if i < 3 else "end", 700) + T(X(i), 312, n[0], 14, INK2, "middle") + T(X(i), 330, n[1], 14, INK2, "middle"))
    ecrire("eco7-horloge", 850, 346, o, "Le coefficient des crédits d'eau des voisines, avant et après, et selon la façon de retirer le temps")
def cartes(g):
    o = []; B = (-.4, -.1, .1, .4)
    for i, (n, t) in enumerate((("moi", "Ses crédits d'eau"), ("voisines", "Ceux des voisines"), ("PME", "Les PME"))): X = 14 + i * 315; o.append(T(X, 26, t, 18, g=700)); fond(o, X, 46, 280, [D5[sum(q >= b for b in B)] for q in g["DEM"][n]])
    o += [f'<rect x="{14+i*102}" y="344" width="98" height="14" fill="{D5[i]}" stroke="#5F7770"/>' + T(63 + i * 102, 376, n, 14, INK2, "middle") for i, n in enumerate(("< −0,4", "−0,4 à −0,1", "presque 0", "0,1 à 0,4", "> 0,4"))]; ecrire("eco7-eau-pme", 960, 388, o, "Changement des crédits d'eau et des PME entre 2006-2011 et 2012-2017")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/05.py"))
    jardins(g); horloge(g); cartes(g); print({k: [int(sum(abs(v) >= .4)), int(sum(abs(v) >= .1))] for k, v in g["DEM"].items()})
