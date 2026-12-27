"""Figures du chapitre 6 d'ECO5 et données de son atelier.   python volumes/ECO5/figures/06.py      Demande numpy et scipy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
DIV = ["#0B6170", "#8FC3CC", "#F7F9F7", "#F3B08A", "#C9500F"]
VERT = "#1F6B46"; CL = ["#F7F9F7", "#FBE3D3", "#F3B08A", "#E07F45", "#C9500F"]
def surprises(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; B = (.5, 1, 1.5, 2)
    for j, (t, q, N) in enumerate((("Densité de PME", "PME", (("Tipaza", 118, 76), ("Illizi", 410, 330))), ("Crédits d'eau", "eau", (("Djelfa", 104, 92), ("Illizi", 410, 330))))):
        v = np.abs(g["CAR"][q]); X, Yy = 14 + j * 440, 56; o.append(T(X, 26, t, 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{CL[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
        for i, n in enumerate(("< 0,5", "", "1 à 1,5", "", "> 2")): o.append(f'<rect x="{X+i*76}" y="418" width="72" height="14" fill="{CL[i]}" stroke="#5F7770"/>' + T(X + i * 76 + 36, 450, n, 14, INK2, "middle"))
        P = {n: (X + (p[0] - x0) * k, 56 + (p[1] - y0) * k) for n, p in zip(g["nom"], f.XY)}
        for n, u, y in N: a, b = P[n]; u += X; o.append(f'<path d="M{a:.0f} {b:.0f}L{u+4 if u < a else u-46} {y-5 if u < a else y-16}" stroke="{INK}" stroke-width="1.2"/><circle cx="{a:.0f}" cy="{b:.0f}" r="3" fill="{INK}"/>' + T(u, y, f'{n} {fr(v[g["nom"].index(n)], 1)}', 15, INK, "end", 700))
    ecrire("eco5-surprises", 880, 460, o, "Taille des résidus du SLX, en écarts-types")
def ellipse(g):
    e = g["ETU"]["PME"]; X, Y = (lambda v: 90 + (v + 1.1) * 420), (lambda v: 40 + (.2 - v) * 300); o = []; L = np.linalg.cholesky(e["V"]) * np.sqrt(2 * 3.214); a = np.linspace(0, 2 * np.pi, 181); P = np.array([e["b"], e["th"]])[:, None] + L @ np.array([np.cos(a), np.sin(a)])
    for v in (-1, -.8, -.6, -.4, -.2, 0, .2): o += [f'<path d="M{X(v):.1f} 40V{Y(-1.1):.1f}" stroke="{INK if not v else FIL}" stroke-width="{1.6 if not v else 1}"/>', T(X(v), Y(-1.1) + 22, fr(v, 1).replace("-", "−") if v else "0", 14, INK2, "middle"), f'<path d="M90 {Y(v):.1f}H{X(.25):.1f}" stroke="{INK if not v else FIL}" stroke-width="{1.6 if not v else 1}"/>', T(80, Y(v) + 5, fr(v, 1).replace("-", "−") if v else "0", 14, INK2, "end")]
    t = e["tot"]; o += [f'<path d="M{X(-1.06):.1f} {Y(t+1.06):.1f}L{X(.2):.1f} {Y(t-.2):.1f}" stroke="{ORA}" stroke-width="2.4" stroke-dasharray="8 6"/>', f'<polygon points="' + " ".join(f"{X(p):.1f},{Y(q):.1f}" for p, q in P.T) + f'" fill="{VERT}" fill-opacity=".18" stroke="{VERT}" stroke-width="3.5"/>', f'<circle cx="{X(e["b"]):.1f}" cy="{Y(e["th"]):.1f}" r="6" fill="{INK}"/>', T(X(-.80), Y(.07), "somme = " + fr(t, 2).replace("-", "−"), 15, ORA, g=700), T(X(-.42), Y(-1.1) + 48, "pente chez soi", 15, INK2, "middle"), T(90, 24, "pente chez les voisines", 15, INK2)]
    ecrire("eco5-ellipse", 690, 490, o, "Ellipse de confiance des deux pentes de l'analphabétisme, densité de PME")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/06.py"))
    surprises(g); ellipse(g); (R / "js/eco5-06.json").write_text(json.dumps({"x": np.round((g["X"][:, 1:] - g["X"][:, 1:].mean(0)) / g["X"][:, 1:].std(0), 5).T.tolist(), "p": np.round(g["pop"] / g["pop"].mean(), 4).tolist()}, separators=(",", ":")), encoding="utf8")
