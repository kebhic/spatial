"""Figures du chapitre 4 d'ECO6 et données de son atelier.   python volumes/ECO6/figures/04.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/03.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ecrire, a.fr
K5 = ["#F7F9F7", "#D3E6E9", "#9CC8D0", "#5FA3AE", "#25717F"]
def carte(o, X, titre, v, B, noms, leg, nom):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o.append(T(X, 26, titre, 17, g=700) + f'<g transform="translate({X-x0*k:.1f} {56-y0*k:.1f}) scale({k:.4f})">')
    for q, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{q["d"]}" fill="{K5[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
    o.append("</g>"); P = {n: (X + (p[0] - x0) * k, 56 + (p[1] - y0) * k) for n, p in zip(nom, f.XY)}
    for n, a_, u, y, anc in noms:
        c, b = P[n]; u += X; o.append(f'<path d="M{c:.0f} {b:.0f}L{u+(4 if anc == "end" else -4)} {y-5}" stroke="{INK}" stroke-width="1.2"/><circle cx="{c:.0f}" cy="{b:.0f}" r="3" fill="{INK}" stroke="{FOND}"/>' + T(u, y, f"{a_} {fr(v[nom.index(n)], 2)}", 15, INK, anc, 700))
    for i, n in enumerate(leg): o.append(f'<rect x="{X+i*78}" y="418" width="74" height="14" fill="{K5[i]}" stroke="#5F7770"/>' + T(X + i * 78 + 37, 450, n, 14, INK2, "middle"))
def voix(g):
    o = []; n = g["nom"]; carte(o, 14, "Une wilaya, une voix, en %", g["voix"], (.24, .27, .30, .33), (("El Bayadh", "El Bayadh", 104, 108, "end"), ("Alger", "Alger", 218, 50, "start"), ("Illizi", "Illizi", 338, 210, "start")), ("< 0,24", "0,24-0,27", "0,27-0,30", "0,30-0,33", "> 0,33"), n)
    carte(o, 474, "Selon les emplois industriels, en %", g["nat"], (.1, .2, .4, .7), (("El Bayadh", "El Bayadh", 104, 108, "end"), ("Alger", "Alger", 218, 50, "start"), ("Illizi", "Illizi", 338, 210, "start")), ("< 0,1", "0,1-0,2", "0,2-0,4", "0,4-0,7", "> 0,7"), n); ecrire("eco6-voix", 900, 460, o, "Effet sur le pays d'un point en moins dans une seule wilaya, deux façons de compter")
def signes(g):
    o = [T(14, 26, "Industrie : reçu et envoyé", 17, g=700)]; X = lambda z: 40 + z / 1.2 * 380; h = np.random.default_rng(1)
    for z in (0, .3, .6, .9, 1.2): o.append(f'<path d="M{X(z):.0f} 60V300" stroke="{FIL}"/>' + T(X(z), 322, fr(-z, 1) if z else "0", 14, INK2, "middle"))
    for y, v, c, n in ((120, g["recu"], "#C9500F", "ce que chacune reçoit"), (230, g["envoi"], "#25717F", "ce que chacune envoie")):
        o.append(T(X(0) + 6, y - 32, n, 15, INK, g=700)); o += [f'<circle cx="{X(-z):.1f}" cy="{y+q:.1f}" r="4.5" fill="{c}" fill-opacity=".75" stroke="{FOND}"/>' for z, q in zip(v, h.uniform(-16, 16, 48))]
    m = -g["im"]; o.append(f'<path d="M{X(m):.0f} 60V300" stroke="{INK}" stroke-width="1.8" stroke-dasharray="6 4"/>' + T(X(m), 52, "la moyenne, la même : −0,64", 15, INK, "middle", 700)); e, il = -g["envoi"].min(), -g["envoi"].max(); o += [T(X(e), 270, "El Bayadh", 14, INK2, "middle"), T(X(il), 270, "Illizi", 14, INK2, "middle"), T(230, 346, "effet indirect, 10 points de plus", 14.5, INK2, "middle")]
    o.append(T(480, 26, "PME : l'indirect, selon la distance", 17, g=700)); Y = lambda z: 95 - z / .6 * 200
    for z in (0, -.2, -.4, -.6): o.append(f'<path d="M520 {Y(z):.0f}H870" stroke="{INK if z == 0 else FIL}"/>' + T(512, Y(z) + 5, fr(z, 1) if z else "0", 14, INK2, "end"))
    for i, v in enumerate(g["ANN"][:4]): x = 540 + i * 84; o.append(f'<rect x="{x}" y="{min(Y(v), Y(0)):.1f}" width="56" height="{max(abs(Y(v)-Y(0)), 1.5):.1f}" fill="{"#C9500F" if v < 0 else "#5FA3AE"}"/>' + T(x + 28, Y(v) - 8 if v > 5e-4 else Y(0) - 8 if abs(v) < 5e-4 else Y(v) + 18, ("+" if v > 5e-4 else "") + (fr(v, 3) if abs(v) > 5e-4 else "0"), 15, INK, "middle", 700) + T(x + 28, 322, f"{i+1} pas", 14, INK2, "middle"))
    ecrire("eco6-signes", 890, 360, o, "Reçu et envoyé pour l'industrie ; deux signes pour les PME")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/04.py"))
    voix(g); signes(g); i = [g["code"].index(q["c"]) for q in f.CARTE["wilayas"]]; Path("js/eco6-04.json").write_text(json.dumps({"emplois": [int(g["emploi"][j]) for j in i], "habitants": [int(g["pop"][j]) for j in i]}), encoding="utf8")
