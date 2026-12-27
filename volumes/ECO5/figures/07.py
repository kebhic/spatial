"""Figures du chapitre 7 d'ECO5 et données de son atelier.   python volumes/ECO5/figures/07.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
DIV = ["#0B6170", "#8FC3CC", "#F7F9F7", "#F3B08A", "#C9500F"]
CM = ["#8B959B", "#1F6B46", "#C9500F", "#0B6170", "#6B4C9A"]; NM = ["régression", "SLX", "SAR", "SEM", "SDM"]
def vainqueur(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []
    for j, (t, q, c, N) in enumerate((("Industrie, BIC : le SAR gagne", "industrie", "BIC", (("Alger", 112, 76), ("Adrar", 104, 340))), ("Eau, AIC : le SAR gagne", "eau", "AIC", (("Djelfa", 104, 92), ("Illizi", 410, 330))))):
        v, g0 = g["SANS"][q, c]; X, Yy = 14 + j * 440, 56; o.append(T(X, 26, t, 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{"#F7F9F7" if z == g0 else CM[z]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>"); P = {n: (X + (p[0] - x0) * k, 56 + (p[1] - y0) * k) for n, p in zip(g["nom"], f.XY)}
        for n, u, y in N: a, b = P[n]; u += X; o.append(f'<path d="M{a:.0f} {b:.0f}L{u+4 if u < a else u-46} {y-5 if u < a else y-16}" stroke="{INK}" stroke-width="1.2"/><circle cx="{a:.0f}" cy="{b:.0f}" r="3" fill="{INK}"/>' + T(u, y, "sans " + n, 15, INK, "end", 700))
    for i, (c, n) in enumerate((("#F7F9F7", "le vainqueur ne change pas"), (CM[1], "le SLX gagne"), (CM[3], "le SEM gagne"), (CM[4], "le SDM gagne"))): x = 14 + (0, 240, 400, 560)[i]; o.append(f'<rect x="{x}" y="418" width="26" height="16" fill="{c}" stroke="#5F7770"/>' + T(x + 34, 432, n, 15, INK2))
    ecrire("eco5-vainqueur", 880, 450, o, "Modèle gagnant quand on retire chaque wilaya")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/07.py"))
    vainqueur(g); (R / "js/eco5-07.json").write_text(json.dumps({q: {"L": np.round(g["ETU"][q]["L"], 3).tolist(), "t": np.round(g["ETU"][q]["t"], 3).tolist(), "s": np.round(g["SANS"][q].T, 3).tolist()} for q in g["Y"]}, separators=(",", ":")), encoding="utf8")
