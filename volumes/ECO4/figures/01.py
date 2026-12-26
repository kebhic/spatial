"""Figures du chapitre 1 d'ECO4 et données de son atelier.   python volumes/ECO4/figures/01.py      Demande numpy."""
import contextlib, importlib.util, io, json, math, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
from figures import SEQ
VERT, BLEU = "#1F6B46", "#0B6170"
def echo(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 430 / (y1 - y0); B = (.12, .14, .15, .17); e = g["ECHO"]; o = [T(16, 28, "Écho de chaque wilaya, avec ρ = 0,5", 18, g=700), f'<g transform="translate({16-x0*k:.1f} {46-y0*k:.1f}) scale({k:.4f})">']
    for w, z in zip(f.CARTE["wilayas"], e): o.append(f'<path d="{w["d"]}" fill="{SEQ[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.3"/>')
    o.append("</g>"); P = {n: (16 + (p[0] - x0) * k, 46 + (p[1] - y0) * k) for n, p in zip(g["nom"], f.XY)}
    for n, X, Y in (("Guelma", 500, 74), ("Laghouat", 500, 170)): u, v = P[n]; i = g["nom"].index(n); o.append(f'<path d="M{u:.0f} {v:.0f}L{X-6} {Y-5}" stroke="{ORA}" stroke-width="1.6"/><circle cx="{u:.0f}" cy="{v:.0f}" r="4.5" fill="{ORA}"/>' + T(X, Y, f"{n} : {fr(e[i], 2)}", 17, INK, g=700) + T(X, Y + 21, f"{int(g['C'][i].sum())} voisines", 15, INK2))
    for i, t in enumerate(("moins de 0,12", "0,12 à 0,14", "0,14 à 0,15", "0,15 à 0,17", "0,17 et plus")): o.append(f'<rect x="500" y="{262+i*32}" width="26" height="20" fill="{SEQ[i]}" stroke="#5F7770"/>' + T(536, 278 + i * 32, t, 16, INK2))
    ecrire("eco4-echo", 680, 490, o, "Écho de chaque wilaya : part de son choc qui revient par ses voisines")
def equation(g):
    W, X, om = g["W"], g["X"], g["om"]; y = np.log(1000 * g["Y"]["industrie"] / g["pop"])[:, None]; r, se, b, e0, e1 = g["mco"](W, X, y); e0, e1 = e0[:, 0], e1[:, 0]; c = g["ETU"]["industrie"]; t = np.linspace(0, .95, 96)
    L = [48 * (e1 @ (e0 - q * e1)) / ((e0 - q * e1) ** 2).sum() for q in t]; E = [(om / (1 - q * om)).sum() for q in t]; U = lambda q: 78 + q * 600; Z = lambda v: 292 - v * 7.4; o = []
    for v in (-10, 0, 10, 20, 30): o.append(f'<path d="M78 {Z(v):.1f}H660" stroke="{INK2 if v == 0 else FIL}" stroke-width="{1.6 if v == 0 else 1}"/>' + T(70, Z(v) + 5, str(v).replace("-", "−"), 15, INK2, "end"))
    for q in (0, .2, .4, .6, .8): o.append(T(U(q), 396, fr(q, 1), 15, INK2, "middle"))
    p = lambda v: "M" + "L".join(f"{U(q):.1f} {Z(z):.1f}" for q, z in zip(t, v) if -12 < z < 34)
    o += [f'<path d="{p(L)}" stroke="{VERT}" stroke-width="3.4" fill="none"/>', f'<path d="{p(E)}" stroke="{BLEU}" stroke-width="3" fill="none" stroke-dasharray="8 5"/>', T(369, 422, "valeur essayée pour ρ", 16, INK2, "middle")]; i = 8; o += [T(U(.03), Z(L[2]) - 14, "voisins et résidus", 17, VERT, g=700), T(U(.66), Z(24), "écho", 17, BLEU, g=700)]
    q = c["mco"]; z = 0; o += [f'<circle cx="{U(q):.0f}" cy="{Z(0):.0f}" r="7" fill="{ORA}"/>', T(U(q) - 6, Z(0) + 27, f"moindres carrés {fr(q, 2)}", 16, ORA, "end", 700)]; q = c["ml"]; z = (om / (1 - q * om)).sum(); o += [f'<circle cx="{U(q):.0f}" cy="{Z(z):.0f}" r="7" fill="{INK}"/>', T(U(q), Z(z) - 40, f"corrigé {fr(q, 2)}", 16, INK, "middle", 700)]
    ecrire("eco4-equation", 690, 436, o, "Les deux équations : annuler la ressemblance, ou la ramener au niveau de l'écho")
def tailles(g):
    U = lambda v: 150 + (v - .1) * 560; o = []; L = list(g["TAILLE"].items())
    for v in (.2, .4, .6, .8, 1): o.append(f'<path d="M{U(v)} 40V{64+len(L)*62}" stroke="{FIL}"/>' + T(U(v), 86 + len(L) * 62, fr(v, 1), 15, INK2, "middle"))
    o.append(f'<path d="M{U(.5)} 34V{64+len(L)*62}" stroke="{INK}" stroke-width="2"/>' + T(U(.5), 26, "vraie valeur", 15, INK, "middle", 700))
    for i, (n, q) in enumerate(L):
        y = 66 + i * 62; o.append(T(136, y + 12, f"{n:,}".replace(",", "\u202f"), 17, INK, "end", 700))
        for m, d, c, k in ((q[0], q[1], ORA, 0), (q[4], q[5], VERT, 22)): o.append(f'<path d="M{U(m-1.96*d):.1f} {y+k}H{U(m+1.96*d):.1f}" stroke="{c}" stroke-width="6" stroke-linecap="round"/><circle cx="{U(m):.1f}" cy="{y+k}" r="6.5" fill="{FOND}" stroke="{c}" stroke-width="3"/>')
    b = 116 + len(L) * 62; o += [f'<path d="M160 {b-5}H190" stroke="{ORA}" stroke-width="6"/>', T(200, b, "moindres carrés", 16, INK2), f'<path d="M360 {b-5}H390" stroke="{VERT}" stroke-width="6"/>', T(400, b, "équation corrigée", 16, INK2)]; ecrire("eco4-tailles", 700, b + 16, o, "Estimations selon le nombre de territoires")
def voisins(g):
    G = g["groupe"]; U = lambda d: 80 + 230 * math.log10(d); Z = lambda v: 330 - (v - .5) * 900; o = []; t = np.geomspace(1, 100, 80)
    for v in (.5, .6, .7, .8): o.append(f'<path d="M80 {Z(v)}H545" stroke="{INK if v == .5 else FIL}" stroke-width="{2 if v == .5 else 1}"/>' + T(70, Z(v) + 5, fr(v, 1), 15, INK2, "end"))
    for d in (1, 2, 5, 10, 20, 50, 100): o.append(T(U(d), 354, str(d), 15, INK2, "middle"))
    for j, (q, c, n) in enumerate(((None, ORA, "sans x"), (0, BLEU, "x au hasard"), (.5, VERT, "x en taches"))):
        o.append(f'<path d="M{"L".join(f"{U(d):.1f} {Z(G(d, t=q)):.1f}" for d in t)}" stroke="{c}" stroke-width="3" fill="none"/>' + T(554, Z(G(100, t=q)) + 5, n, 17, c, g=700))
        for d, r in g["VOIS"].items(): o.append(f'<circle cx="{U(d):.1f}" cy="{Z(r[j][1]):.1f}" r="4.5" fill="{FOND}" stroke="{c}" stroke-width="2"/>')
    o += [T(312, 380, "nombre de voisins de chaque territoire", 16, INK2, "middle"), T(90, Z(.5) - 8, "vraie valeur", 15, INK, g=700)]; ecrire("eco4-voisins", 670, 394, o, "Limite des moindres carrés selon le nombre de voisins")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/01.py"))
    echo(g); equation(g); tailles(g); voisins(g); u = g["urb"]; (R / "js/eco4-01.json").write_text(json.dumps({"v": [np.flatnonzero(l).tolist() for l in g["C"]], "x": np.round((u - u.mean()) / u.std(), 4).tolist()}, separators=(",", ":")), encoding="utf8")
