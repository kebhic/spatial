"""Figures du chapitre 3 d'ECO6 et données de son atelier.   python volumes/ECO6/figures/03.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/03.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
DIV = ["#0B6170", "#8FC3CC", "#F7F9F7", "#F3B08A", "#C9500F"]
K5 = ["#F7F9F7", "#D3E6E9", "#9CC8D0", "#5FA3AE", "#25717F"]
def retours(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; v = 100 * g["ret"]; B = (6, 7, 8, 9); X, Yy = 14, 56; o.append(T(X, 26, "Taux de retour", 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
    for q, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{q["d"]}" fill="{K5[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
    o.append("</g>"); P = {n: (X + (p[0] - x0) * k, 56 + (p[1] - y0) * k) for n, p in zip(g["nom"], f.XY)}; nom = g["nom"]
    for n, a_, u, y in (("Bechar", "Béchar", 100, 330), ("Laghouat", "Laghouat", 122, 120), ("Guelma", "Guelma", 396, 130)): c, b = P[n]; u += X; o.append(f'<path d="M{c:.0f} {b:.0f}L{u+4 if u < c else u-46} {y-5 if u < c else y-16}" stroke="{INK}" stroke-width="1.2"/><circle cx="{c:.0f}" cy="{b:.0f}" r="3" fill="{INK}" stroke="{FOND}"/>' + T(u, y, f'{a_} {fr(v[nom.index(n)], 0)}\u00a0%', 15, INK, "end", 700))
    for i, n in enumerate(("< 6 %", "6 à 7", "7 à 8", "8 à 9", "> 9 %")): o.append(f'<rect x="{X+i*78}" y="418" width="74" height="14" fill="{K5[i]}" stroke="#5F7770"/>' + T(X + i * 78 + 37, 450, n, 14, INK2, "middle"))
    a = g["ami"]; U = lambda z: 500 + (z - .12) / .16 * 350; Z = lambda z: 390 - (z - 4) / 8 * 320; o.append(T(500, 26, "Taux de retour, en %", 16, g=700))
    for z in (4, 6, 8, 10, 12): o.append(f'<path d="M500 {Z(z):.0f}H850" stroke="{FIL}"/>' + T(492, Z(z) + 5, str(z), 14, INK2, "end"))
    for z in (.12, .16, .2, .24, .28): o.append(T(U(z), 410, fr(z, 2), 14, INK2, "middle"))
    for n, p, q in zip(nom, a, v): e = n in ("Guelma", "Laghouat", "Bechar"); o.append(f'<circle cx="{U(p):.1f}" cy="{Z(q):.1f}" r="{6 if e else 4.5}" fill="{"#C9500F" if e else "#5FA3AE"}" stroke="{FOND}"/>')
    for n, a_, dx, dy, c in (("Guelma", "Guelma", -10, -6, "end"), ("Laghouat", "Laghouat", 12, 5, "start"), ("Bechar", "Béchar", 6, -13, "middle")): i = nom.index(n); o.append(T(U(a[i]) + dx, Z(v[i]) + dy, a_, 15, "#A03F0A", c, 700))
    o.append(T(675, 436, "moyenne de 1 / (nombre de voisines), chez mes voisines", 14.5, INK2, "middle")); ecrire("eco6-retours", 880, 460, o, "Taux de retour des 48 wilayas, carte et explication")
def boucle(g):
    W = g["W"]; q = np.linspace(0, .9, 91); D = np.array([100 * (np.diag(np.linalg.inv(np.eye(48) - r * W)) - 1) for r in q]); o = []; X = lambda r: 60 + r / .9 * 620; Y = lambda z: 330 - min(z, 80) / 80 * 300
    o.append(f'<rect x="{X(.23):.0f}" y="30" width="{X(.77)-X(.23):.0f}" height="300" fill="#8B959B" fill-opacity=".18"/>')
    for z in (0, 20, 40, 60, 80): o.append(f'<path d="M60 {Y(z):.0f}H680" stroke="{FIL}"/>' + T(52, Y(z) + 5, f"{z}", 14, INK2, "end"))
    for r in (0, .2, .4, .6, .8): o.append(T(X(r), 352, fr(r, 1), 14, INK2, "middle"))
    for c, y, w, d in (("#C9500F", 100 * (1 / (1 - q ** 2) - 1), 2.5, "7 5"), ("#5FA3AE", D.max(1), 2, "0"), ("#0A3F4A", D.mean(1), 3.5, "0"), ("#5FA3AE", D.min(1), 2, "0")): o.append(f'<path d="M' + "L".join(f"{X(a):.1f} {Y(b):.1f}" for a, b in zip(q, y) if b <= 80) + f'" fill="none" stroke="{c}" stroke-width="{w}" stroke-dasharray="{d}"/>')
    r = g["r"]; m = 100 * g["ret"].mean(); o.append(f'<circle cx="{X(r):.1f}" cy="{Y(m):.1f}" r="6" fill="#0A3F4A" stroke="{FOND}" stroke-width="2"/>' + T(X(r), Y(m) + 24, "industrie : 8 %", 15, INK, "middle", 700)); e = D[-1]
    o += [T(X(.60), 44, "plafond", 15, "#A03F0A", "end", 700), T(690, Y(e.max()) + 5, "le plus grand", 15, "#25717F"), T(690, Y(e.mean()) + 5, "la moyenne", 15, INK, g=700), T(690, Y(e.min()) + 5, "le plus petit", 15, "#25717F"), T(370, 376, "force ρ", 15, INK2, "middle"), T(60, 20, "taux de retour, en %", 15, INK2), T(X(.24), 50, "ρ : 0,23 à 0,77", 14, INK2)]; ecrire("eco6-boucle", 820, 390, o, "Taux de retour selon la force rho")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/03.py"))
    retours(g); boucle(g)
