"""Figures du chapitre 2 d'ECO3 et données de son atelier.   python volumes/ECO3/figures/02.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
from figures import SEQ
VERT, BLEU = "#1F6B46", "#2F6FA8"
def cartes(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 330 / (y1 - y0); o = []; B = (15, 20, 25, 30)
    for q, (t, v) in enumerate((("Chez moi : x", g["ana"]), ("Chez mes voisines : Wx", g["W"] @ g["ana"]))):
        U = 16 + q * 440; o.append(T(U, 26, t, 18, g=700) + f'<g transform="translate({U-x0*k:.1f} {42-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{SEQ[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
    for i, t in enumerate(("moins de 15 %", "15 à 20", "20 à 25", "25 à 30", "30 et plus")): o.append(f'<rect x="{16+i*140}" y="390" width="22" height="16" fill="{SEQ[i]}" stroke="#5F7770"/>' + T(44 + i * 140, 403, t, 15, INK2))
    ecrire("eco3-voisines", 850, 420, o, "Analphabétisme de chaque wilaya, et moyenne de ses voisines")
def parts(g):
    X = lambda v: 330 + (v + 2) * 200; o = []; L = []
    for v, t in (("analphabétisme", "Analphabétisme"), ("urbanisation", "Urbanisation")):
        q = g["EFF"][v]; L += [(f"{t} : direct", q[0], q[1], VERT, 0), ("indirect", q[2], q[3], BLEU, 0), ("total", q[4], q[5], ORA, 1)]
    for v in (-2, -1.5, -1, -.5, 0, .5): o.append(f'<path d="M{X(v)} 20V262" stroke="{INK if v == 0 else FIL}" stroke-width="{1.5 if v == 0 else .8}"/>' + T(X(v), 284, fr(v), 15, INK2, "middle"))
    for i, (t, b, e, c, G) in enumerate(L): y = 40 + i * 38 + (14 if i > 2 else 0); o.append(T(312, y + 5, t, 16, INK, "end", 700 if G else 400) + f'<path d="M{X(b-g["T5"]*e):.1f} {y}H{X(b+g["T5"]*e):.1f}" stroke="{c}" stroke-width="{5 if G else 3}"/><circle cx="{X(b):.1f}" cy="{y}" r="{8 if G else 6}" fill="{c}"/>')
    o.append(T(580, 308, "variation du logarithme, pour 10 points, intervalle à 95 %", 15, INK2, "middle")); ecrire("eco3-parts", 860, 320, o, "Effets direct, indirect et total du modèle SLX")
def voisinages(g):
    C = g["COMP"]; X = lambda v: 260 + (v + 5) * 88; o = []; N = {"distance^-": "distance, puissance ", "route^-": "route, puissance "}
    for v in range(-5, 2): o.append(f'<path d="M{X(v)} 40V{52+len(C)*32}" stroke="{INK if v == 0 else FIL}" stroke-width="{1.5 if v == 0 else .8}"/>' + T(X(v), 74 + len(C) * 32, str(v).replace("-", "−"), 15, INK2, "middle"))
    o.append(T(836, 28, "AIC", 15, INK2, "middle", 700))
    for i, (k, q) in enumerate(C.items()):
        y = 58 + i * 32; t = k
        for u, z in N.items(): t = t.replace(u, z)
        c = ORA if q[4] > .4 else VERT; o.append(T(246, y + 5, t, 16, INK, "end") + f'<path d="M{X(q[3]-g["T5"]*q[4]):.1f} {y}H{X(q[3]+g["T5"]*q[4]):.1f}" stroke="{c}" stroke-width="3.4"/><circle cx="{X(q[3]):.1f}" cy="{y}" r="6.5" fill="{c}"/>' + T(836, y + 5, fr(q[0]), 15, INK, "middle", 700 if q[0] == min(z[0] for z in C.values()) else 400))
    o.append(T(524, 98 + len(C) * 32, "effet total de l'analphabétisme, intervalle à 95 %", 15, INK2, "middle")); ecrire("eco3-voisinages", 880, 112 + len(C) * 32, o, "Effet total selon onze définitions du voisinage")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/02.py"))
    cartes(g); parts(g); voisinages(g); H = lambda M: [[int(round(M[i, j])) for j in range(i)] for i in range(48)]
    (R / "js/eco3-02.json").write_text(json.dumps({"vol": H(g["VOL"]), "route": H(g["ROU"]), "f": [[int(j) for j in np.flatnonzero(c)] for c in g["C"]], "m": {k: [round(float(v), 4) for v in (q[1], q[2], q[4], q[0])] for k, q in g["COMP"].items()}}, separators=(",", ":")), encoding="utf8")
