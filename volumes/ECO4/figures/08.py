"""Figures du chapitre 8 d'ECO4 et données de son atelier.   python volumes/ECO4/figures/08.py      Demande numpy et scipy."""
import contextlib, importlib.util, io, json, math, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
from figures import SEQ
VERT = "#1F6B46"
def zoom(g):
    o = []; Z = lambda v: 330 - v * 760
    for j, (t, D) in enumerate((("Zoomer : le même pays", g["ZOOM"]), ("Marcher : un pays plus grand", g["MARCHE"]))):
        x = 60 + j * 430; U = lambda n: x + 20 + (math.log(n) - math.log(16)) / math.log(2500 / 16) * 320; o.append(T(x, 28, t, 18, g=700))
        for v in (0, .1, .2, .3): o.append(f'<path d="M{x} {Z(v):.0f}H{x+360}" stroke="{INK2 if v == 0 else FIL}"/>' + (T(x - 8, Z(v) + 5, fr(v, 1), 15, INK2, "end") if j == 0 else ""))
        L = list(D.values())
        for n, *_ in L: o.append(T(U(n), 354, f"{n:,}".replace(",", "\u202f"), 15, INK2, "middle"))
        for i, c, d in ((1, VERT, ""), (2, ORA, ' stroke-dasharray="8 5"')): o.append(f'<path d="M' + "L".join(f"{U(q[0]):.1f} {Z(q[i]):.1f}" for q in L) + f'" stroke="{c}" stroke-width="3.4" fill="none"{d}/>' + "".join(f'<circle cx="{U(q[0]):.1f}" cy="{Z(q[i]):.1f}" r="6" fill="{c}"/>' for q in L))
        o.append(T(x + 180, 380, "nombre de points", 16, INK2, "middle"))
    o += [T(410, Z(.306) - 14, "vraie marge", 16, VERT, "end", 700), T(290, Z(.05) - 22, "marge annoncée", 16, ORA, g=700)]; ecrire("eco4-zoom", 870, 396, o, "Marge vraie et marge annoncée de la moyenne, quand on zoome et quand on marche")
def voisins(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; i = g["nom"].index("Bejaia")
    for j, q in enumerate((4, 24)):
        X, Yy = 14 + j * 440, 56; o.append(T(X, 26, f"Les {q} plus proches", 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for w, r, m in zip(f.CARTE["wilayas"], g["rang"][i], range(48)): o.append(f'<path d="{w["d"]}" fill="{ORA if m == i else SEQ[2] if r <= q else "#FFFFFF"}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
    o += [f'<rect x="250" y="418" width="26" height="18" fill="{ORA}"/>', T(284, 432, "Béjaïa", 16, INK2), f'<rect x="400" y="418" width="26" height="18" fill="{SEQ[2]}" stroke="#5F7770"/>', T(434, 432, "ses voisines", 16, INK2)]; ecrire("eco4-voisins", 880, 448, o, "Voisines de Béjaïa : les 4 puis les 24 chefs-lieux les plus proches")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/08.py"))
    zoom(g); voisins(g); u = g["c5"]["urb"]; K = (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 40, 47); G = np.linspace(-.99, .99, 100); ld = []
    for k in K: om = np.linalg.eigvals(((g["rang"] >= 1) & (g["rang"] <= k)) / k); ld.append(np.round(np.log(abs(1 - G[:, None] * om)).sum(1), 4).tolist())
    (R / "js/eco4-08.json").write_text(json.dumps({"k": K, "ld": ld, "v": [np.argsort(r)[1:].tolist() for r in g["rang"]], "x": np.round((u - u.mean()) / u.std(), 5).tolist()}, separators=(",", ":")), encoding="utf8")
