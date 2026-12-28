"""Figures du chapitre 3 d'ECO7.   python volumes/ECO7/figures/03.py      Demande numpy."""
import contextlib, importlib.util, io, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g08", ICI.parents[1] / "ECO6/figures/08.py"); q8 = importlib.util.module_from_spec(s); s.loader.exec_module(q8)
R, T, INK, INK2, FIL, FOND, ecrire, fr, fond = q8.R, q8.T, q8.INK, q8.INK2, q8.FIL, q8.FOND, q8.ecrire, q8.fr, q8.fond
D5 = ("#C9500F", "#F3B08A", "#F7F9F7", "#8FC3CC", "#0B6170"); C3 = ("#C9500F", "#25717F", "#7A5BA6")
def cadre(o, x0, l, bx, by, gx, gy, t, ux, uy, k=0):
    X = lambda z: x0 + (z - bx[0]) / (bx[1] - bx[0]) * l; Y = lambda z: 290 - (z - by[0]) / (by[1] - by[0]) * 220; o.append(T(x0 - 46, 26, t, 17, g=700) + T(x0 - 46, 50, uy, 14, INK2) + T(x0 + l / 2, 336, ux, 14, INK2, "middle"))
    o += [f'<path d="M{x0} {Y(z):.0f}h{l}" stroke="{INK2 if z == 0 and by[0] < 0 else FIL}"/>' + T(x0 - 8, Y(z) + 5, fr(z, k) if abs(z) > 1e-9 else "0", 14, INK2, "end") for z in gy] + [T(X(z), 312, str(z), 14, INK2, "middle") for z in gx]; return X, Y
ligne = lambda X, Y, x, y, c, l=3: f'<path d="M' + "L".join(f"{X(a):.1f} {Y(b):.1f}" for a, b in zip(x, y)) + f'" fill="none" stroke="{c}" stroke-width="{l}"/>'
def copies(g):
    o = []; x, y = g["X3"], g["Y3"]; X, Y = cadre(o, 60, 310, (0, 8), (4, 16), (0, 2, 4, 6, 8), (4, 8, 12, 16), "Six copies", "heures de travail", "note"); b = g["H"](1); o.append(f'<path d="M{X(.5):.0f} {Y(10+b*-3.5):.1f}L{X(7.5):.0f} {Y(10+b*3.5):.1f}" stroke="{INK}" stroke-width="2.5" stroke-dasharray="7 5"/>' + T(X(.6), Y(10 - b * 3.5) + 26, "tout mélangé", 14, INK, g=700))
    for i in range(3): o.append(ligne(X, Y, x[:, i], y[:, i], C3[i], 2.5) + "".join(f'<circle cx="{X(a):.1f}" cy="{Y(c):.1f}" r="6" fill="{C3[i]}" stroke="{FOND}"/>' for a, c in zip(x[:, i], y[:, i])) + T(X(x[1, i]) - 8, Y(y[1, i]) - 10, "ABC"[i], 16, C3[i], "end", 700))
    X, Y = cadre(o, 500, 310, (0, 100), (1, 2.2), (0, 25, 50, 75, 100), (1, 1.5, 2), "La pente, selon la tare", "part de la moyenne retirée, en %", "pente", 1); p = np.arange(0, 101); o.append(ligne(X, Y, p, [g["H"](1 - q / 100) for q in p], "#25717F"))
    for q, n, a, dx in ((0, "aucune : 1,27", "start", 4), (50, "la moitié : 1,60", "end", -10), (100, "complète : 2", "end", -12)): z = g["H"](1 - q / 100); o.append(f'<circle cx="{X(q):.0f}" cy="{Y(z):.1f}" r="6" fill="#C9500F" stroke="{FOND}"/>' + T(X(q) + dx, Y(z) + (24 if q == 0 else -13), n, 15, INK, a, 700))
    ecrire("eco7-copies", 850, 346, o, "Six copies, et la pente selon la part de la moyenne retirée")
def curseur(g):
    o = []; p = np.arange(0, 101); X, Y = cadre(o, 60, 330, (0, 100), (-.2, .6), (0, 25, 50, 75, 100), (-.2, 0, .2, .4, .6), "La pente, selon la tare", "part de la moyenne retirée, en %", "pente", 1)
    for k, c, n, xy in (([0, 10], "#7A5BA6", "2 dates", (30, .30)), (list(range(11)), "#C9500F", "11 dates", (62, .53))):
        v = [g["pente"](g["demi"](g["X"][k], 1 - q / 100), g["demi"](g["Y"][k], 1 - q / 100)) for q in p]; f, b = g["DT"][len(k)][:2]; q = 100 * (1 - f); o.append(ligne(X, Y, p, v, c) + f'<circle cx="{X(q):.1f}" cy="{Y(b):.1f}" r="7" fill="{c}" stroke="{FOND}" stroke-width="2"/>' + T(X(xy[0]), Y(xy[1]), n, 15, c, "middle", 700) + T(X(q) - 12, Y(b) + (20 if len(k) < 3 else 22), fr(b, 2), 15, c, "end", 700))
    P, l = g["PHI"], g["R1"]["prof"]; m = l.max(); ok = l > m - 60; X, Y = cadre(o, 510, 310, (70, 100), (-60, 5), (70, 80, 90, 100), (-60, -40, -20, 0), "Ce que disent les données", "part de la moyenne retirée, en %", "vraisemblance (log), écart au sommet", 0); q = 100 * (1 - P[ok]); w = q >= 70; o.append(ligne(X, Y, q[w], (l[ok] - m)[w], "#C9500F") + f'<circle cx="{X(100*(1-g["R1"]["f"])):.1f}" cy="{Y(0):.1f}" r="7" fill="#C9500F" stroke="{FOND}" stroke-width="2"/>' + T(X(100 * (1 - g["R1"]["f"])) - 12, Y(0) - 9, "95 %", 16, INK, "end", 700)); ecrire("eco7-curseur", 850, 346, o, "La pente et la vraisemblance selon la part de la moyenne retirée")
def partage(g):
    o = []; B = (-.4, -.1, .1, .4)
    for i, (t, z) in enumerate((("Le visage", g["VIS"]), ("Expliqué", g["EXP"]), ("Inexpliqué", g["RES"]))): X = 14 + i * 315; o.append(T(X, 26, t, 18, g=700) + T(X + (120, 100, 120)[i], 26, f"Moran {fr(g['moran'](z), 2)}", 14, INK2)); fond(o, X, 46, 280, [D5[sum(q >= b for b in B)] for q in z])
    o += [f'<rect x="{14+i*102}" y="344" width="98" height="14" fill="{D5[i]}" stroke="#5F7770"/>' + T(63 + i * 102, 376, n, 14, INK2, "middle") for i, n in enumerate(("< −0,4", "−0,4 à −0,1", "presque 0", "0,1 à 0,4", "> 0,4"))]; ecrire("eco7-partage", 960, 388, o, "Le visage de chaque wilaya : la part expliquée et la part inexpliquée")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/03.py"))
    copies(g); curseur(g); partage(g)
