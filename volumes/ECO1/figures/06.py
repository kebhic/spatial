"""Figures du chapitre 6 d'ECO1 et données de son atelier.   python volumes/ECO1/figures/06.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI / "01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
from figures import SEQ
VERT, BLEU = "#1F6B46", "#2F6FA8"
def miroir(H):
    o = []
    for q, (v, t) in enumerate(zip(H.values(), ("Histoire 1 : θ = 3, ρ = 0,5", "Histoire 2 : θ = 12, ρ = 0", "Histoire 3 : θ = 7,5, ρ = 0,25"))):
        U = 24 + q * 305; o.append(T(U, 28, t, 17, g=700))
        for l, (e, n) in enumerate(zip(v, ("trois amies", "trois villes sur une route"))):
            Z = 205 + l * 205; o.append(T(U, Z - 143, n, 15, INK2) + f'<path d="M{U} {Z}H{U+240}" stroke="{FIL}" stroke-width="2"/>')
            for i, z in enumerate(e): X = U + 18 + i * 76; h = 10.5 * z; o.append((f'<rect x="{X}" y="{Z-h:.1f}" width="52" height="{h:.1f}" fill="{ORA if i == 0 else SEQ[3]}"/>' if z > .01 else "") + T(X + 26, Z - h - 8, fr(z, 0 if abs(z - round(z)) < 1e-6 else 1), 16, INK, "middle", 700) + T(X + 26, Z + 20, "ABC"[i], 15, INK, "middle"))
    ecrire("eco1-miroir", 920, 442, o, "Effet d'une hausse de x en A selon trois histoires : identique dans un groupe, différent sur une route")
def fausses(g):
    v = g["g"][2018 - 2004]; W = g["W"]; I = lambda x: (x - x.mean()) @ W @ (x - x.mean()) / ((x - x.mean()) @ (x - x.mean())); h = np.random.default_rng(3); p = h.permutation(48); x0, y0, x1, y1 = f.CARTE["boite"]; k = 330 / (y1 - y0); o = []
    for q, (t, e) in enumerate((("Vraie carte, 2018", v), ("Fausse carte : les mêmes valeurs, mélangées", v[p]))):
        U = 16 + q * 430; o.append(T(U, 26, t, 18, g=700) + T(U, 48, f"Moran : {fr(I(e), 2)}", 15, INK2) + f'<g transform="translate({U-x0*k:.1f} {62-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], e): o.append(f'<path d="{w["d"]}" fill="{SEQ[sum(z >= b for b in (2, 4, 6, 8))]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
    for i, t in enumerate(("moins de 2 %", "2 à 4", "4 à 6", "6 à 8", "8 % et plus")): o.append(f'<rect x="{16+i*130}" y="410" width="22" height="16" fill="{SEQ[i]}" stroke="#5F7770"/>' + T(44 + i * 130, 423, t, 14, INK2))
    ecrire("eco1-fausses", 860, 440, o, "Croissance des PME en 2018 : vraie carte et carte mélangée")
def placebos(g):
    o = []; X = lambda v: 190 + (v + .45) / 1.25 * 560
    for l, (n, q) in enumerate(g["FAUX"].items()):
        Z = 118 + l * 112; c, b = np.histogram(q, 50, (-.45, .8)); m = 82 / c.max(); r = g["RES"][n][0]
        for i, z in enumerate(c): o.append(f'<rect x="{X(b[i]):.1f}" y="{Z-z*m:.1f}" width="{X(b[1])-X(b[0])-1:.1f}" height="{z*m:.1f}" fill="{SEQ[2]}"/>')
        o += [f'<path d="M190 {Z}H750" stroke="{INK2}"/><path d="M{X(r):.1f} {Z-88}V{Z}" stroke="{ORA}" stroke-width="4"/>', T(X(r) + 8, Z - 72, fr(r, 2), 17, ORA, g=700)] + [T(176, Z - 34 + 20 * i, u, 16, INK, "end", 700) for i, u in enumerate({"rien": ("sans effets",), "effets d'année": ("effets d'année",)}.get(n, ("effets d'année", "et de wilaya")))]
    for v in (-.4, -.2, 0, .2, .4, .6, .8): o.append(T(X(v), 366, fr(v), 15, INK2, "middle"))
    o += [T(470, 390, "pente de la croissance des « voisines », un an avant", 15, INK2, "middle"), T(190, 20, "en vert : 4 999 fausses cartes ; en orange : la vraie", 15, INK2)]
    ecrire("eco1-placebos", 790, 402, o, "Pente des vraies voisines comparée à celles de voisines tirées au hasard, selon les effets retirés")
def mondes(g):
    o = []; Y = lambda v: 200 - v * 330; N = ("l'an dernier", "la même année", "l'an prochain", "l'an dernier, à passé égal")
    for v in (-.2, 0, .2, .4): o.append(f'<path d="M60 {Y(v)}H760" stroke="{INK2 if v == 0 else FIL}" stroke-width="{1.4 if v == 0 else .8}"/>' + T(50, Y(v) + 5, fr(v), 15, INK2, "end"))
    for i, n in enumerate(N):
        X = 140 + i * 180; o.append(T(X, 292, n, 15, INK, "middle", 700))
        for d, k, c in ((-26, "influence (0,2)", BLEU), (26, "choc régional durable, mal mesuré", VERT)): b, e = g["SIM"][k]; o.append(f'<path d="M{X+d} {Y(b[i]-e[i]):.1f}V{Y(b[i]+e[i]):.1f}" stroke="{c}" stroke-width="3.5"/><circle cx="{X+d}" cy="{Y(b[i]):.1f}" r="7" fill="{c}"/>')
        z = Y(g["DON"][i]); o.append(f'<path d="M{X-9} {z:.1f}L{X} {z-9:.1f}L{X+9} {z:.1f}L{X} {z+9:.1f}z" fill="{ORA}"/>')
    for x, c, t in ((70, ORA, "les 48 wilayas"), (230, BLEU, "monde avec influence"), (430, VERT, "monde sans aucune influence")): o.append(f'<circle cx="{x}" cy="24" r="7" fill="{c}"/>' + T(x + 14, 29, t, 16, c, g=700))
    ecrire("eco1-mondes", 800, 310, o, "Quatre pentes mesurées, et ce que donnent deux mondes simulés opposés")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/06.py"))
    miroir(g["HIST"]); fausses(g); placebos(g); mondes(g); (R / "js/eco1-06.json").write_text(json.dumps(np.round(g["g"], 2).tolist(), separators=(",", ":")), encoding="utf8")
