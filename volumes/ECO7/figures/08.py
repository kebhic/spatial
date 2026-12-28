"""Figures du chapitre 8 d'ECO7 et données de son atelier.   python volumes/ECO7/figures/08.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g03", ICI / "03.py"); q3 = importlib.util.module_from_spec(s); s.loader.exec_module(q3)
R, T, INK, INK2, FIL, FOND, ecrire, fr, fond, cadre, ligne = q3.R, q3.T, q3.INK, q3.INK2, q3.FIL, q3.FOND, q3.ecrire, q3.fr, q3.fond, q3.cadre, q3.ligne; OR, BL, VI = "#C9500F", "#25717F", "#7A5BA6"; K5 = q3.q8.K5
pts = lambda X, Y, x, y, c, r=6: "".join(f'<circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="{r}" fill="{c}" stroke="{FOND}"/>' for a, b in zip(x, y))
tir = lambda s: s.replace("/>", ' stroke-dasharray="7 5"/>')
def pointure(g):
    o = []; x = g["X6"]
    for x0, y, p, c, t in ((60, g["YN"], g["pN"], OR, "Nord"), (500, g["YS"], g["pS"], BL, "Sud")): X, Y = cadre(o, x0, 310, (.6, 3.4), (2, 14), (1, 2, 3), (2, 6, 10, 14), t, "aide x", "résultat y"); m = y.mean(); e = (.8, 3.2); o += [ligne(X, Y, e, [m + p * (a - 2) for a in e], c), tir(ligne(X, Y, e, [m + g["pM"] * (a - 2) for a in e], INK, 2.5)), pts(X, Y, x, y, c), T(X(3.2) - 8, Y(m + p * 1.2) + (-14 if p > 0 else 24), "pente " + fr(p, 0), 16, c, "end", 700), (T(X(.75), Y(11.2), "pente commune 1", 15, INK, g=700) if p > 0 else T(X(3.2) - 8, Y(m + 1.2) - 12, "pente commune 1", 15, INK, "end", 700))]
    ecrire("eco7-pointure", 850, 346, o, "Deux zones, deux pentes, et la pente moyenne")
def influence(g):
    o = [T(14, 26, "Ce que perd la statistique de 2015", 17, g=700)]; B = (1, 3, 8, 14); fond(o, 14, 46, 290, [K5[sum(q >= b for b in B)] for q in g["INF"]]); o += [f'<rect x="{14+i*72}" y="352" width="68" height="14" fill="{K5[i]}" stroke="#5F7770"/>' + T(48 + i * 72, 384, n, 14, INK2, "middle") for i, n in enumerate(("< 1", "1 à 3", "3 à 8", "8 à 14", "> 14"))]
    X, Y = cadre(o, 480, 300, (2008, 2022), (1500, 4500), (2008, 2012, 2015, 2018, 2022), (2000, 3000, 4000), "Nombre de PME", "", "", 0); a = range(2008, 2023); o.append(f'<path d="M{X(2015):.0f} 60V290" stroke="{INK2}" stroke-dasharray="4 4"/>')
    for n, c, dy in (("Tissemsilt", OR, (2020, 4150)), ("Naâma", BL, (2019, 1700)), ("Tamanrasset", VI, (2013.8, 3050))): k = g["code"][g["nom"].index(n)]; v = [g["PM"][f"{b}-12", k] for b in a]; o.append(ligne(X, Y, a, v, c) + T(X(dy[0]), Y(dy[1]), n, 15, c, "end", 700))
    ecrire("eco7-influence", 800, 396, o, "Les wilayas qui font la rupture, et leur nombre de PME")
def ruptures(g):
    o = []; a = list(g["DAT"]); X, Y = cadre(o, 60, 330, (2007.5, 2019.5), (0, 60), (2008, 2011, 2015, 2019), (20, 40, 60), "Statistique de rupture", "date de la rupture", "chaque époque a ses effets"); s = g["SEU"]["époques séparées"]; v, w = (g["RU"][k][:, 2] for k in ("époques séparées", "sans les trois wilayas"))
    o += [tir(f'<path d="M60 {Y(s):.1f}h330" stroke="{INK}" stroke-width="2"/>'), T(64, Y(s) - 8, "vrai seuil : 47", 14.5, INK, g=700), tir(f'<path d="M60 {Y(3.84):.1f}h330" stroke="{INK2}" stroke-width="1.5"/>'), T(52, Y(3.84) + 3, "3,84", 13, INK2, "end"), ligne(X, Y, a, v, OR), pts(X, Y, a, v, OR, 5), ligne(X, Y, a, w, BL), pts(X, Y, a, w, BL, 5), T(X(2015) + 10, Y(52) - 6, "48 wilayas", 15, OR, g=700), T(X(2010.3), Y(16), "sans les trois", 15, BL, "middle", 700)]
    X, Y = cadre(o, 510, 320, (2009.5, 2022.5), (-.3, .4), (2010, 2014, 2018, 2022), (-.2, 0, .2, .4), "L'écho, par fenêtres de 7 ans", "fin de la fenêtre", "écho ρ", 1); f = [b + 6 for b in g["FE"]]; lo, hi = g["BA"]; o.insert(0, '<path d="M' + "L".join(f"{X(b):.1f} {Y(z):.1f}" for b, z in [*zip(f, hi), *list(zip(f, lo))[::-1]]) + f'Z" fill="#8B959B" fill-opacity=".25"/>'); o += [ligne(X, Y, f, g["FO"][:, 0], OR), pts(X, Y, f, g["FO"][:, 0], OR, 5), ligne(X, Y, f, g["F45"][:, 0], BL), pts(X, Y, f, g["F45"][:, 0], BL, 4), T(X(2016), Y(-.145), "sans écho : 95 % des mondes", 14, INK2, "middle"), T(X(2011), Y(.24), "bleu : sans les trois", 14.5, BL, g=700)]
    ecrire("eco7-ruptures", 850, 346, o, "La statistique de rupture à chaque date, et l'écho par fenêtres")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/08.py"))
    pointure(g); influence(g); ruptures(g); Path("js/eco7-08.json").write_text(json.dumps(dict(s=round(float(g["SEU"]["époques séparées"]), 1), c=round(float(g["SEU"]["effets communs"]), 1), trois=[k["n"] for k in q3.q8.f.CARTE["wilayas"] if g["TROIS"][g["code"].index(k["c"])]]), ensure_ascii=False), encoding="utf8")
