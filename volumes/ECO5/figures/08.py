"""Figures du chapitre 8 d'ECO5 et données de son atelier.   python volumes/ECO5/figures/08.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
DIV = ["#0B6170", "#8FC3CC", "#F7F9F7", "#F3B08A", "#C9500F"]
def examinateurs(g):
    o = []; noms = list(g["FAM"]); P = (("PME", "PME", -2.6, .6), ("Industrie", "industrie", -4, .6), ("Eau", "eau", -2.8, 2.2)); L = 212; Y = lambda i: 62 + i * 27
    for i, n in enumerate(noms): o.append(T(200, Y(i) + 5, n, 15, INK, "end", 700 if i == 0 else 400))
    for j, (t, q, a, b) in enumerate(P):
        x = lambda v: L + j * 226 + (v - a) / (b - a) * 208; o.append(T(L + j * 226 + 104, 30, t, 17, INK, "middle", 700) + f'<path d="M{x(0):.1f} 44V{Y(13)+16}" stroke="{INK2}" stroke-width="1.5"/>')
        for v in range(int(np.ceil(a)), int(b) + 1): o.append((f'<path d="M{x(v):.1f} 44V{Y(13)+16}" stroke="{FIL}"/>' if v else "") + T(x(v), Y(13) + 34, str(v).replace("-", "−"), 14, INK2, "middle"))
        for i, z in enumerate(g["SEN"][q]["T"]):
            m, s = z["tm"], 1.96 * z["sm"]; assert a <= m - s and m + s <= b, (q, i, m, s); net = abs(m) > s; o.append(f'<path d="M{x(m-s):.1f} {Y(i)}H{x(m+s):.1f}" stroke="{"#0B6170" if net else "#8B959B"}" stroke-width="2.4"/><circle cx="{x(m):.1f}" cy="{Y(i)}" r="5.5" fill="{"#0B6170" if net else FOND}" stroke="{"#0B6170" if net else "#8B959B"}" stroke-width="2"/>')
    ecrire("eco5-examinateurs", 890, 470, o, "Effet total de l'analphabétisme selon la matrice, trois études")
def souffleur(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; B = np.log([.5, .8, 1.25, 2])
    for j, (t, e, N) in enumerate((("La wilaya seule est cachée", "elle seule", (("Tipaza", 112, 76), ("Bechar", 90, 330))), ("Ses voisines aussi", "et ses voisines", (("Tipaza", 112, 76), ("Bechar", 90, 330))))):
        v = g["VAL"]["industrie", e]["SAR"]; X, Yy = 14 + j * 440, 56; o.append(T(X, 26, t + " : erreur " + fr(g["rac"](v), 2), 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{DIV[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>"); P = {n: (X + (p[0] - x0) * k, 56 + (p[1] - y0) * k) for n, p in zip(g["nom"], f.XY)}
        for i, n in enumerate(("< 0,5", "0,5 à 0,8", "± 25 %", "1,25 à 2", "> 2")): o.append(f'<rect x="{X+i*78}" y="418" width="74" height="14" fill="{DIV[i]}" stroke="#5F7770"/>' + T(X + i * 78 + 37, 450, n, 14, INK2, "middle"))
        for n, u, y in N: a, b = P[n]; u += X; o.append(f'<path d="M{a:.0f} {b:.0f}L{u+4 if u < a else u-46} {y-5 if u < a else y-16}" stroke="{INK}" stroke-width="1.2"/><circle cx="{a:.0f}" cy="{b:.0f}" r="3" fill="{INK}"/>' + T(u, y, f'{n.replace("Bechar", "Béchar")} × {fr(np.exp(v[g["nom"].index(n)]), 2)}', 15, INK, "end" if u < a else "end", 700))
    ecrire("eco5-souffleur", 880, 460, o, "Emploi industriel : valeur observée divisée par la valeur prévue par le SAR, deux examens")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/08.py"))
    examinateurs(g); souffleur(g); (R / "js/eco5-08.json").write_text(json.dumps({q: [[np.round(z, 5).tolist() for z in g["VAL"][q, e].values()] for e in g["CACHE"]] for q in g["Y"]}, separators=(",", ":")), encoding="utf8")
