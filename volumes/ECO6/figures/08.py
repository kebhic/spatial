"""Figures du chapitre 8 d'ECO6 et données de son atelier.   python volumes/ECO6/figures/08.py      Demande numpy."""
import contextlib, importlib.util, io, json, math, os, runpy
from pathlib import Path
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g04", ICI / "04.py"); q4 = importlib.util.module_from_spec(s); s.loader.exec_module(q4)
f, R, T, INK, INK2, FIL, FOND, ecrire, fr, K5, carte = q4.f, q4.R, q4.T, q4.INK, q4.INK2, q4.FIL, q4.FOND, q4.ecrire, q4.fr, q4.K5, q4.carte
def fond(o, X, Y, H, coul):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = H / (y1 - y0); o.append(f'<g transform="translate({X-x0*k:.1f} {Y-y0*k:.1f}) scale({k:.4f})">'); o += [f'<path d="{w["d"]}" fill="{c}" stroke="#5F7770" stroke-width="{.68/k:.1f}"/>' for w, c in zip(f.CARTE["wilayas"], coul)]; o.append("</g>"); return [(X + (p[0] - x0) * k, Y + (p[1] - y0) * k) for p in f.XY]
def loupe(g):
    o = []; d, e = g["CAR"]["Garde (direct)"], g["CAR"]["Envoie (indirect)"]
    for i, (v, c, t, u) in enumerate(((d, g["quantiles"](d), "Direct, quantiles", "grossi 19 fois"), (d, g["egales"](d, bas=0), "Direct, depuis zéro", "une seule couleur"), (e, g["quantiles"](e), "Envoyé, quantiles", "grossi 1,3 fois"), (e, g["egales"](e, bas=0), "Envoyé, depuis zéro", "non grossi"))):
        X = 14 + i * 240; o.append(T(X, 26, t, 16, g=700) + T(X, 48, f"{fr(v.min(), 1)} à {fr(v.max(), 1)} % ; {u}", 14, INK2)); fond(o, X, 66, 215, [K5[q] for q in c])
    ecrire("eco6-loupe", 960, 296, o, "Mêmes nombres, deux découpages, pour l'effet direct et l'effet envoyé")
def encre(g):
    o = [T(14, 26, "En % : +13,2 partout", 17, g=700), T(474, 26, "En emplois", 17, g=700)]; fond(o, 14, 56, 340, [K5[3]] * 48); P = fond(o, 474, 56, 340, [FOND] * 48); J = g["JOB"]; m = J.max(); ray = lambda z: 34 * math.sqrt(z / m)
    for i in sorted(range(48), key=lambda i: -J[i]): o.append(f'<circle cx="{P[i][0]:.1f}" cy="{P[i][1]:.1f}" r="{ray(J[i]):.1f}" fill="#C9500F" fill-opacity=".45" stroke="#8A3208"/>')
    n = g["nom"]; a, b = P[n.index("Alger")]; c, d = P[n.index("Tindouf")]; o += [f'<path d="M{a+18:.0f} {b-20:.0f}L735 44" stroke="{INK}" stroke-width="1.2"/>', T(740, 46, "Alger : 11 400", 15, INK, g=700), f'<path d="M{c:.0f} {d+6:.0f}V330" stroke="{INK}" stroke-width="1.2"/>', T(c - 20, 348, "Tindouf : 66", 15, INK, g=700)]
    for i, z in enumerate((500, 2000, 10000)): q = ray(z); x = 520 + (0, 60, 145)[i]; o.append(f'<circle cx="{x}" cy="{486-q:.1f}" r="{q:.1f}" fill="#C9500F" fill-opacity=".45" stroke="#8A3208"/>' + T(x, 506, f"{z:,}".replace(",", "\u00a0"), 14, INK2, "middle"))
    ecrire("eco6-encre", 900, 518, o, "Le même effet, en pour cent et en emplois")
def doute(g):
    o = []; n = g["nom"]; L = (("Laghouat", "Laghouat", 104, 108, "end"), ("Djelfa", "Djelfa", 250, 50, "start"), ("Illizi", "Illizi", 338, 210, "start")); carte(o, 14, "L'effet estimé, en %", g["pt"], (.05, .2, .5, 1), L, ("< 0,05", "0,05-0,2", "0,2-0,5", "0,5-1", "> 1"), n); k = len(o); carte(o, 474, "Chance de dépasser 0,5 %", 100 * g["PR"], (5, 25, 50, 95), L, ("< 5 %", "5 à 25", "25 à 50", "50 à 95", "> 95 %"), n)
    import re; o[k:] = [re.sub(r"(Laghouat|Djelfa|Illizi) (\d+),\d\d<", lambda m: f"{m[1]} {round(100 * g['PR'][n.index(m[1])])} %<", z) for z in o[k:]]; ecrire("eco6-doute", 900, 460, o, "L'effet d'un point en moins à Djelfa, et la chance qu'il dépasse 0,5 %")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/08.py"))
    loupe(g); encre(g); doute(g); i = [g["code"].index(w["c"]) for w in f.CARTE["wilayas"]]; Path("js/eco6-08.json").write_text(json.dumps([[round(float(v[j]), 5) for j in i] for v in g["CAR"].values()]), encoding="utf8")
