"""Figures du chapitre 1 d'ECO6 et données de son atelier.   python volumes/ECO6/figures/01.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
DIV = ["#0B6170", "#8FC3CC", "#F7F9F7", "#F3B08A", "#C9500F"]
D7 = ["#0B6170", "#5FA3AE", "#C3DEE2", "#F7F9F7", "#FAD9C4", "#F0A070", "#C9500F"]; B7 = (-10, -3, -.5, .5, 3, 10)
def photofilm(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; e = g["EST"]["industrie", "SAR"]; w = g["nom"].index("Setif"); photo = np.zeros(48); photo[w] = -.5 * e["b"][1]
    for j, (t, v, N) in enumerate((("La photo", photo, (("Setif", "Sétif", 112, 76),)), ("La fin du film", -.5 * e["S"][1][:, w], (("Setif", "Sétif", 112, 76), ("Jijel", "Jijel", 408, 150), ("Biskra", "Biskra", 408, 210))))):
        v = 100 * (np.exp(v) - 1); X, Yy = 14 + j * 440, 56; o.append(T(X, 26, t, 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for q, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{q["d"]}" fill="{D7[sum(z >= b for b in B7)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>"); P = {n: (X + (p[0] - x0) * k, 56 + (p[1] - y0) * k) for n, p in zip(g["nom"], f.XY)}
        for n, a_, u, y in N: a, b = P[n]; u += X; o.append(f'<path d="M{a:.0f} {b:.0f}L{u+4 if u < a else u-46} {y-5 if u < a else y-16}" stroke="{INK}" stroke-width="1.2"/><circle cx="{a:.0f}" cy="{b:.0f}" r="3" fill="{INK}"/>' + T(u, y, f'{a_} +{fr(v[g["nom"].index(n)], 0)}\u00a0%', 15, INK, "end", 700))
    for i, (c, n) in enumerate(zip(D7[3:], ("presque rien", "+0,5 à +3 %", "+3 à +10 %", "plus de 10 %"))): o.append(f'<rect x="{14+i*180}" y="418" width="26" height="16" fill="{c}" stroke="#5F7770"/>' + T(48 + i * 180, 432, n, 15, INK2))
    ecrire("eco6-photofilm", 880, 450, o, "Effet de 5 points d'analphabétisme en moins à Sétif, photo et film")
def lecture(g):
    h = np.random.default_rng(611); W, part, c = g["W"], g["part"], g["CORR"][.5]; V = np.linalg.inv(np.eye(48) - .5 * W); o = []; X = lambda v: 70 + (v + .5) / 1.5 * 640; Y = lambda v: 330 - (v - .6) / 1.5 * 300
    for v in (0, .25, .5, .75, 1, -.25): o.append(f'<path d="M{X(v):.0f} 30V330" stroke="{FIL}"/>' + T(X(v), 352, fr(v, 2).replace("-", "−"), 14, INK2, "middle"))
    for v, t in ((1, "β, la photo"), (c["direct"], "effet direct moyen"), (2, "effet total")): o.append(f'<path d="M70 {Y(v):.1f}H710" stroke="{INK}" stroke-width="1.6" stroke-dasharray="{"0" if v == 2 else "7 5"}"/>' + T(720, Y(v) + (14 if v == 1 else -4 if v < 2 else 5), t, 15, INK, g=700) + T(62, Y(v) + (12 if v == 1 else 0 if v < 2 else 5), fr(v, 2), 14, INK2, "end"))
    for _ in range(1500):
        x = np.linalg.solve(np.eye(48) - h.uniform(-.98, .998) * W, h.normal(size=48)); a, b = part(x, W), part(x, V)
        if -.5 <= a <= 1: o.append(f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="2.2" fill="#8B959B" fill-opacity=".55"/>')
    for n, r, v, dx, dy in (("urbanisation", part(g["urb"], W), c["urb"], -12, -34), ("analphabétisme", part(g["ana"], W), c["ana"], -20, -34), ("variable très lisse", .98, c["lisse"], -90, 74)): o.append(f'<path d="M{X(r):.0f} {Y(v):.0f}L{X(r)+dx:.0f} {Y(v)+dy+(6 if dy < 0 else -14):.0f}" stroke="{INK}" stroke-width="1.2"/><circle cx="{X(r):.1f}" cy="{Y(v):.1f}" r="7" fill="#C9500F" stroke="{FOND}" stroke-width="2"/>' + T(X(r) + dx, Y(v) + dy, f"{n} {fr(v, 2)}", 15, "#A03F0A", "end", 700))
    o += [T(390, 378, "ressemblance de x entre voisines (indice de Moran)", 15, INK2, "middle"), T(70, 20, "pente de la régression, divisée par β", 15, INK2)]; ecrire("eco6-lecture", 880, 392, o, "Pente de la régression ordinaire quand un SAR est vrai, selon la forme de la variable")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/01.py"))
    photofilm(g); lecture(g); (R / "js/eco6-01.json").write_text(json.dumps({q: [[round(float(e["r"]) if m in ("SAR", "SDM") else 0., 5), round(float(e["b"][1]), 5), round(float(e["t"][1]), 5)] for m in g["NOM"] for e in [g["EST"][q, m]]] for q in g["Y"]}, separators=(",", ":")), encoding="utf8")
