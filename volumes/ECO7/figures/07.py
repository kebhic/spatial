"""Figures du chapitre 7 d'ECO7.   python volumes/ECO7/figures/07.py      Demande numpy."""
import contextlib, importlib.util, io, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g03", ICI / "03.py"); q3 = importlib.util.module_from_spec(s); s.loader.exec_module(q3)
R, T, INK, INK2, FIL, FOND, ecrire, fr, fond, cadre, ligne, D5 = q3.R, q3.T, q3.INK, q3.INK2, q3.FIL, q3.FOND, q3.ecrire, q3.fr, q3.fond, q3.cadre, q3.ligne, q3.D5; OR, BL = "#C9500F", "#25717F"
pts = lambda X, Y, x, y, c: "".join(f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="6" fill="{c}" stroke="{FOND}"/>' for a, b in zip(x, y))
def pluie(g):
    o = []; a = (1, 2, 3); X, Y = cadre(o, 60, 310, (.7, 3.3), (-1, 7), a, (0, 2, 4, 6), "Sous la pluie", "année", "eau reçue")
    o += [ligne(X, Y, a, (2, 4, 6), OR) + pts(X, Y, a, (2, 4, 6), OR), ligne(X, Y, a, (0, 0, 0), BL) + pts(X, Y, a, (0, 0, 0), BL), ligne(X, Y, a, (1, 2, 3), INK2, 2).replace("/>", ' stroke-dasharray="7 5"/>'), T(X(1.9), Y(4) - 14, "A et B", 16, OR, "middle", 700), T(X(2), Y(0) + 24, "C et D", 16, BL, "middle", 700), T(X(3) - 4, Y(3) + 22, "moyenne", 14.5, INK2, "end")]
    X, Y = cadre(o, 500, 310, (.7, 3.3), (-1.5, 1.5), a, (-1, 0, 1), "Après la tare", "année", "reste"); o += [ligne(X, Y, a, (-1, 0, 1), OR) + pts(X, Y, a, (-1, 0, 1), OR), ligne(X, Y, a, (1, 0, -1), BL) + pts(X, Y, a, (1, 0, -1), BL), T(X(3) - 8, Y(1) - 14, "A et B", 16, OR, "end", 700), T(X(3) - 8, Y(-1) + 26, "C et D", 16, BL, "end", 700)]; ecrire("eco7-pluie", 850, 346, o, "Quatre communes sous la pluie, avant et après la tare")
def parapluies(g):
    o = []; B = (.6, .9, 1.1, 1.4)
    for i, (t, k) in enumerate((("PME", "PME"), ("Crédits d'eau", "eau"))): b, m, _ = g["SE"][k]; X = 14 + i * 440; o.append(T(X, 26, t, 18, g=700) + T(X + (70, 150)[i], 26, f"de {fr(b.min(), 2)} à {fr(b.max(), 2)} ; Moran {fr(m, 2)}", 14.5, INK2)); fond(o, X, 46, 330, [D5[sum(q >= c for c in B)] for q in b])
    o += [f'<rect x="{14+i*102}" y="394" width="98" height="14" fill="{D5[i]}" stroke="#5F7770"/>' + T(63 + i * 102, 426, n, 14, INK2, "middle") for i, n in enumerate(("< 0,6", "0,6 à 0,9", "comme le pays", "1,1 à 1,4", "> 1,4"))]; ecrire("eco7-parapluies", 870, 438, o, "La sensibilité de chaque wilaya à la moyenne du pays")
def remede(g):
    o = []; P = range(5); N1 = ("date", "moyenne", "1", "2", "3"); N2 = ("", "du pays", "facteur", "facteurs", "facteurs")
    for x0, t in ((60, "L'écho des PME"), (500, "Dans des mondes simulés")):
        X, Y = cadre(o, x0, 310, (-.35, 4.35), (-.15, .5), (), (0, .1, .2, .3, .4), t, "", "écho ρ", 1); o += [T(X(i), 312, a, 14, INK2, "middle") + T(X(i), 330, b, 14, INK2, "middle") for i, a, b in zip(P, N1, N2)]
        if x0 < 99:
            for i, q in enumerate(g["RES"]["PME"]): o.append(f'<path d="M{X(i):.1f} {Y(q["a"]):.1f}V{Y(q["c"]):.1f}" stroke="{BL}" stroke-width="3"/><circle cx="{X(i):.1f}" cy="{Y(q["r"]):.1f}" r="6.5" fill="{BL}" stroke="{FOND}"/>' + T(X(i) + (10 if i < 4 else -10), Y(q["r"]) - 8, fr(q["r"], 2), 14.5, INK, "start" if i < 4 else "end", 700))
        else:
            for k, c, n, xy in (("écho seul", BL, "vrai écho de 0,30, sans pluie", (4.3, .36)), ("pluie seule", OR, "pluie, sans écho", (1.5, .11))): v = g["MON"][k][:, 0]; o += [ligne(X, Y, P, v, c) + pts(X, Y, P, v, c), T(X(xy[0]), Y(xy[1]), n, 15, c, "end" if xy[0] > 4 else "start", 700)]
    ecrire("eco7-remede", 850, 346, o, "L'écho selon ce que l'on retire, dans les données et dans des mondes simulés")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/07.py"))
    pluie(g); parapluies(g); remede(g)
