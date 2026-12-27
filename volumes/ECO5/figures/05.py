"""Figures du chapitre 5 d'ECO5 et données de son atelier.   python volumes/ECO5/figures/05.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
DIV = ["#0B6170", "#8FC3CC", "#F7F9F7", "#F3B08A", "#C9500F"]
VERT = "#1F6B46"; CL = ["#C9500F", "#F7F9F7", "#A9D0A0", "#5DA36C", "#1F6B46"]
def couverture(g):
    X, Y = (lambda v: 80 + v * 78), (lambda v: 360 - v * 330); o = []
    for v in (0, .25, .5, .75, .95): o.append(f'<path d="M80 {Y(v):.1f}H704" stroke="{INK if v == .95 else FIL}" stroke-width="{2 if v == .95 else 1}"/>' + T(70, Y(v) + 5, f"{100*v:.0f} %", 15, INK2, "end"))
    o.append(T(700, Y(.95) - 8, "promis : 95 %", 15, INK, "end", 700)); o += [T(X(v), 384, str(v), 15, INK2, "middle") for v in range(0, 9, 2)] + [T(X(4), 410, "taille de l'effet oublié, γ", 15, INK2, "middle")]
    for r, c, y in ((.5, VERT, .80), (.7, "#0B6170", .665), (.9, ORA, .33)): v = g["COU"][r]; o.append(f'<polyline points="' + " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in zip(g["GAM"], v)) + f'" fill="none" stroke="{c}" stroke-width="4"/>' + T(X(g["GAM"][v.argmin()]), Y(y), f"r = {fr(r, 1)}", 16, c, "middle", 700))
    ecrire("eco5-couverture", 730, 422, o, "Couverture d'un intervalle à 95 % après un choix de modèle")
def djelfa(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; B = (-.05, .5, 3, 10)
    for j, (t, m) in enumerate((("En montant : la régression", "régression"), ("En descendant : le SLX", "SLX"))):
        v = g["CAR"]["PME", m]; X, Yy = 14 + j * 440, 56; o.append(T(X, 26, t, 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{CL[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
        for i, n in enumerate(("< 0,5 %", "0,5 à 3", "3 à 10", "> 10 %")): o.append(f'<rect x="{X+i*90}" y="418" width="86" height="14" fill="{CL[i+1]}" stroke="#5F7770"/>' + T(X + i * 90 + 43, 450, n, 14, INK2, "middle"))
        P = {n: (X + (p[0] - x0) * k, 56 + (p[1] - y0) * k) for n, p in zip(g["nom"], f.XY)}
        for n, u, y in (("Djelfa", 104, 96),) + ((("Laghouat", 104, 170),) if j else ()): a, b = P[n]; u += X; o.append(f'<path d="M{a:.0f} {b:.0f}L{u+4} {y-5}" stroke="{INK}" stroke-width="1.2"/><circle cx="{a:.0f}" cy="{b:.0f}" r="3" fill="{INK}"/>' + T(u, y, f'{n} {fr(v[g["nom"].index(n)], 0 if n == "Djelfa" else 1)} %', 15, INK, "end", 700))
    ecrire("eco5-djelfa", 880, 460, o, "Effet prévu d'une baisse de l'analphabétisme à Djelfa, selon deux modèles")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/05.py"))
    couverture(g); djelfa(g); D = json.loads((R / "js/eco5-02.json").read_text(encoding="utf8")); (R / "js/eco5-05.json").write_text(json.dumps({"x": D["x"][:2], "y": D["y"], "om": D["om"], "b": D["b"], "s": D["s"], "sd": round(float(g["X"][:, 2].std()), 5)}, separators=(",", ":")), encoding="utf8")
