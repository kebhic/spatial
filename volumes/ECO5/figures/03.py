"""Figures du chapitre 3 d'ECO5 et données de son atelier.   python volumes/ECO5/figures/03.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
DIV = ["#0B6170", "#8FC3CC", "#F7F9F7", "#F3B08A", "#C9500F"]
VERT = "#1F6B46"
def casque(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; B = (-1, -.35, .35, 1)
    for j, (t, v) in enumerate((("Ce que Wŷ apporte de neuf", g["CAR"][0]), ("Résidus", g["CAR"][1]))):
        X, Yy = 14 + j * 440, 56; o.append(T(X, 26, t, 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{DIV[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
        for i, n in enumerate(("< −1", "", "", "", "> 1")): o.append(f'<rect x="{X+i*76}" y="418" width="72" height="14" fill="{DIV[i]}" stroke="#5F7770"/>' + T(X + i * 76 + 36, 450, n, 14, INK2, "middle"))
        P = {n: (X + (p[0] - x0) * k, 56 + (p[1] - y0) * k) for n, p in zip(g["nom"], f.XY)}
        for n, m, u, y in (("Boumerdès", "Boumerdes", 122, 72), ("Béchar", "Bechar", 100, 150)):
            a, b = P[m]; u += X; o.append(f'<path d="M{a:.0f} {b:.0f}L{u+4} {y-5}" stroke="{INK}" stroke-width="1.2"/><circle cx="{a:.0f}" cy="{b:.0f}" r="3" fill="{INK}"/>' + T(u, y, f'{n} {fr(v[g["nom"].index(m)], 1).replace("-", "−")}', 15, INK, "end", 700))
    ecrire("eco5-casque", 880, 460, o, "Emploi industriel : apport des valeurs prévues voisines, et résidus")
def bruit(g):
    o = []; Y = lambda v: 330 - v * 2.7
    for j, (k, t, a) in enumerate((("err", "Test des erreurs", "bruit : la vraie influence ρ"), ("lag", "Test de l'influence", "bruit : la vraie dépendance λ"))):
        X0 = 60 + j * 440; X = lambda r: X0 + r * 440; o.append(T(X0, 28, t, 18, g=700))
        for v in (0, 25, 50, 75, 100): o.append(f'<path d="M{X0} {Y(v)}H{X(.8)}" stroke="{FIL}"/>' + (T(X0 - 8, Y(v) + 5, f"{v} %", 14, INK2, "end") if not j else ""))
        o += [T(X(r), 352, fr(r, 1) if r else "0", 14, INK2, "middle") for r in (0, .2, .4, .6, .8)] + [T(X(.4), 380, a, 15, INK2, "middle")]
        for n, c in ((48, VERT), (480, ORA)):
            for i, w in ((0, 1.6), (1, 4.5)): o.append(f'<polyline points="' + " ".join(f"{X(r):.1f},{Y(v[i]):.1f}" for r, v in zip(g["NIV"], g["BRU"][k, n])) + f'" fill="none" stroke="{c}" stroke-width="{w}"/>')
    for i, (c, n) in enumerate(((VERT, "48 territoires"), (ORA, "480 territoires"))): o.append(f'<path d="M{60+i*170} 408h34" stroke="{c}" stroke-width="4.5"/>' + T(102 + i * 170, 413, n, 15, INK2))
    o += [f'<path d="M420 408h34" stroke="{INK2}" stroke-width="1.6"/>', T(462, 413, "test simple", 15, INK2), f'<path d="M570 408h34" stroke="{INK2}" stroke-width="4.5"/>', T(612, 413, "test robuste", 15, INK2)]
    ecrire("eco5-bruit", 880, 426, o, "Fausses alertes des tests simples et robustes selon la force du bruit")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/03.py"))
    casque(g); bruit(g)
