"""Figures du chapitre 2 d'ECO7 et données de son atelier.   python volumes/ECO7/figures/02.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g08", ICI.parents[1] / "ECO6/figures/08.py"); q8 = importlib.util.module_from_spec(s); s.loader.exec_module(q8)
f, R, T, INK, INK2, FIL, FOND, ecrire, fr, K5, fond = q8.f, q8.R, q8.T, q8.INK, q8.INK2, q8.FIL, q8.FOND, q8.ecrire, q8.fr, q8.K5, q8.fond
D5 = ("#C9500F", "#F3B08A", "#F7F9F7", "#8FC3CC", "#0B6170"); C3 = ("#C9500F", "#25717F", "#7A5BA6")
def balance(g):
    o = []
    for x0, x, y, t, b, bx, by, gx, gy in ((60, g["X3"], g["Y3"], "Lu sur la balance", g["P3"][0], (0, 12), (10, 50), (0, 4, 8, 12), (10, 20, 30, 40, 50)), (500, g["tare"](g["X3"]), g["tare"](g["Y3"]), "Après la tare", g["P3"][3], (-2, 2), (-4, 4), (-2, -1, 0, 1, 2), (-4, -2, 0, 2, 4))):
        X = lambda z: x0 + (z - bx[0]) / (bx[1] - bx[0]) * 310; Y = lambda z: 300 - (z - by[0]) / (by[1] - by[0]) * 230; o.append(T(x0 - 46, 26, t, 17, g=700) + T(x0 - 46, 50, "entreprises", 14, INK2) + T(x0 + 155, 340, "aides", 14, INK2, "middle")); o += [f'<path d="M{x0} {Y(z):.0f}h310" stroke="{FIL}"/>' + T(x0 - 8, Y(z) + 5, fr(z, 0) if z else "0", 14, INK2, "end") for z in gy] + [T(X(z), 320, fr(z, 0) if z else "0", 14, INK2, "middle") for z in gx]
        L = (1, 11.5) if x0 < 99 else (-1.5, 1.5); m, n = x.mean(), y.mean(); o.append(f'<path d="M{X(L[0]):.0f} {Y(n+b*(L[0]-m)):.1f}L{X(L[1]):.0f} {Y(n+b*(L[1]-m)):.1f}" stroke="{INK}" stroke-width="2.5" stroke-dasharray="7 5"/>' + T(x0 + 306, 92 if x0 < 99 else 282, f"pente {fr(b, 2) if x0 < 99 else '2'}", 16, INK, "end", 700))
        for i in (2, 1, 0):
            q = np.argsort(x[:, i]); dy = 0
            if x0 < 99: o.append(f'<path d="M' + "L".join(f"{X(x[k, i]):.1f} {Y(y[k, i]):.1f}" for k in q) + f'" fill="none" stroke="{C3[i]}" stroke-width="2"/>' + T(X(x[q[0], i]) - 9, Y(y[q[0], i]) + (20 if i else 5), "ABC"[i], 16, C3[i], "end", 700))
            o += [f'<circle cx="{X(x[k, i]):.1f}" cy="{Y(y[k, i]):.1f}" r="{6 if x0 < 99 else 6 + 0 * i}" fill="{C3[i]}" stroke="{FOND}"/>' for k in q]
        if x0 > 99: o += [T(X(1) - 14, Y(2) - 6, "A, B", 15, INK, "end", 700), T(X(-1) + 14, Y(-2) + 16, "A, B", 15, INK, g=700), T(X(0) + 12, Y(0) + 20, "C, et l'année 2", 15, INK, g=700)]
    ecrire("eco7-balance", 850, 350, o, "Trois communes, avant et après la tare")
def quatre(g):
    o = [T(14, 26, "Pente des projets ANSEJ", 17, g=700), T(500, 26, "Écho ρ du SAR", 17, g=700)]
    for x0, lo, hi, gr in ((150, -.4, .8, (-.4, 0, .4, .8)), (500, -.2, 1, (-.2, 0, .2, .4, .6, .8, 1))):
        X = lambda z: x0 + (z - lo) / (hi - lo) * (290 if x0 < 200 else 330); o += [f'<path d="M{X(z):.0f} 44V262" stroke="{INK2 if z == 0 else FIL}"/>' + T(X(z), 282, fr(z, 1) if z else "0", 14, INK2, "middle") for z in gr]
        for k, n in enumerate(("aucun effet", "wilaya", "date", "wilaya et date")):
            y = 72 + 54 * k; m, s = g["MC"][k], g["SA"][k]; v, a, b = (m[0], m[0] - 2.01 * m[1], m[0] + 2.01 * m[1]) if x0 < 200 else s[:3]; c = "#C9500F" if x0 < 200 else "#25717F"
            if x0 < 200: o.append(T(14, y + 5, n, 15.5, INK, g=700 if k == 3 else 400))
            o.append(f'<path d="M{X(a):.1f} {y}H{X(b):.1f}" stroke="{c}" stroke-width="3"/><circle cx="{X(v):.1f}" cy="{y}" r="6.5" fill="{c}"/>' + T(X(v), y - 13, fr(v, 2), 15, INK, "middle", 700))
            if x0 > 200: z = g["FE"][k][0]; o.append(f'<circle cx="{X(z):.1f}" cy="{y}" r="6.5" fill="{FOND}" stroke="#8A3208" stroke-width="2"/>' + T(X(z), y + 24, fr(z, 2), 14, "#8A3208", "middle"))
    o.append('<circle cx="512" cy="306" r="6.5" fill="#25717F"/>' + T(526, 311, "estimé", 14.5, INK2) + f'<circle cx="602" cy="306" r="6.5" fill="{FOND}" stroke="#8A3208" stroke-width="2"/>' + T(616, 311, "monde sans écho", 14.5, INK2)); ecrire("eco7-quatre", 850, 324, o, "Quatre choix d'effets fixes : la pente et l'écho")
def cartes(g):
    o = []; k = g["DA"].index("2014-06"); B1, B2 = (5, 10, 15, 25), (-.4, -.1, .1, .4); v = np.exp(g["Y"][k])
    for i, (t, z, B, K) in enumerate((("Le niveau", v, B1, K5), ("L'effet de wilaya", g["MU"], B2, D5), ("Le reste", g["tare"](g["Y"])[k], B2, D5))): X = 14 + i * 315; o.append(T(X, 26, t, 18, g=700)); fond(o, X, 46, 280, [K[sum(q >= b for b in B)] for q in z])
    for x, K, N in ((14, K5, ("< 5", "5-10", "10-15", "15-25", "> 25")), (420, D5, ("< −0,4", "−0,4 à −0,1", "presque 0", "0,1 à 0,4", "> 0,4"))):
        l = 56 if x < 99 else 98; o += [f'<rect x="{x+i*(l+4)}" y="344" width="{l}" height="14" fill="{K[i]}" stroke="#5F7770"/>' + T(x + i * (l + 4) + l / 2, 376, n, 14, INK2, "middle") for i, n in enumerate(N)]
    ecrire("eco7-tare", 960, 388, o, "PME en juin 2014 : le niveau, l'effet de wilaya et le reste")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/02.py")); h1 = runpy.run_path(str(ICI.parent / "code/01.py"))
    balance(g); quatre(g); cartes(g); i = [g["code"].index(w["c"]) for w in f.CARTE["wilayas"]]; mois = {"06": "juin", "12": "déc."}; L = lambda z: [[round(float(v[j]), 4) for j in i] for v in z]
    Path("js/eco7-02.json").write_text(json.dumps(dict(ld=[round(float(v), 5) for v in g["LD"][::5]], ansej=dict(d=[mois[a[5:]] + " " + a[:4] for a in g["DA"]], x=L(g["X"]), y=L(g["Y"])), eau=dict(d=[str(a) for a in range(2006, 2018)], x=L(h1["PAN"]["eau"]), y=L(h1["PAN"]["PME"][3:15])))), encoding="utf8")
