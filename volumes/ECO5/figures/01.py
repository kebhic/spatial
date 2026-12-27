"""Figures du chapitre 1 d'ECO5 et données de son atelier.   python volumes/ECO5/figures/01.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
DIV = ["#0B6170", "#8FC3CC", "#F7F9F7", "#F3B08A", "#C9500F"]
def fumee(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; e, loc = g["LOC"]
    for j, (t, v, B, L) in enumerate((("Résidus, en écarts-types", e, (-1, -.35, .35, 1), ("< −1", "", "", "", "> 1")), ("Contribution à l'indice", loc, (-.8, -.1, .1, .8), ("< −0,8", "", "", "", "> 0,8")))):
        X, Yy = 14 + j * 440, 56; o.append(T(X, 26, t, 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{DIV[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
        for i, n in enumerate(L): o.append(f'<rect x="{X+i*76}" y="418" width="72" height="14" fill="{DIV[i]}" stroke="#5F7770"/>' + T(X + i * 76 + 36, 450, n, 14, INK2, "middle"))
    P = {n: (454 + (p[0] - x0) * k, 56 + (p[1] - y0) * k) for n, p in zip(g["nom"], f.XY)}
    for n, X, Y, q in (("Alger", 572, 70, "end"), ("Constantine", 874, 150, "end")): u, v = P[n]; o.append(f'<path d="M{u:.0f} {v:.0f}L{X+4 if Y < 100 else X-40} {Y-5 if Y < 100 else Y-15}" stroke="{INK}" stroke-width="1.2"/><circle cx="{u:.0f}" cy="{v:.0f}" r="3" fill="{INK}"/>' + T(X, Y, f'{n} {fr(loc[g["nom"].index(n)], 1).replace("-", "−")}', 15, INK, q, 700))
    ecrire("eco5-fumee", 880, 460, o, "Emploi industriel : résidus et contribution de chaque wilaya à l'indice de Moran")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/01.py"))
    fumee(g); X = g["XL"][:, 1:]; X = (X - X.mean(0)) / X.std(0); (R / "js/eco5-01.json").write_text(json.dumps({"x": np.round(X[:, [0, 1, 2, 3]].T, 5).tolist(), "y": {q: np.round(v, 5).tolist() for q, v in g["Y"].items()}}, separators=(",", ":")), encoding="utf8")
