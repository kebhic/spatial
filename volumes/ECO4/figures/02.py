"""Figures du chapitre 2 d'ECO4 et données de son atelier.   python volumes/ECO4/figures/02.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
VERT, BLEU = "#1F6B46", "#0B6170"; DIV = ["#0B6170", "#8FC3CC", "#F7F9F7", "#F3B08A", "#C9500F"]
moins = lambda v, k=1: fr(v, k).replace("-", "−")
def forces():
    U = lambda q: 70 + (q + .1) * 520; Z = lambda v: 52 - v * 118; t = np.linspace(-.1, .93, 120); d = np.log(1 - t * t); e = -np.log(5 - 8 * t + 5 * t * t); o = []
    for v in (0, -.5, -1, -1.5, -2): o.append(f'<path d="M70 {Z(v)}H610" stroke="{FIL}"/>' + T(62, Z(v) + 5, moins(v), 15, INK2, "end"))
    for q in (0, .25, .5, .75): o.append(T(U(q), 314, fr(q, 2), 15, INK2, "middle"))
    for y, c, w in ((d, BLEU, 3), (e, ORA, 3), (d + e, VERT, 4)): o.append('<path d="M' + "L".join(f"{U(q):.1f} {Z(v):.1f}" for q, v in zip(t, y) if v > -2.05) + f'" stroke="{c}" stroke-width="{w}" fill="none"/>')
    m = np.log(1 / 3); o += [f'<path d="M{U(.5)} {Z(m):.0f}V292" stroke="{VERT}" stroke-width="1.6" stroke-dasharray="4 4"/><circle cx="{U(.5)}" cy="{Z(m):.1f}" r="7" fill="{VERT}"/>', T(U(.5) - 6, Z(m) + 30, "sommet : 0,5", 16, VERT, "end", 700), T(U(.06), Z(0) - 10, "le déterminant retient", 16, BLEU, g=700), T(U(.38), Z(-.62) - 8, "l'ajustement pousse", 16, ORA, "middle", 700), T(340, 340, "valeur essayée pour ρ", 16, INK2, "middle")]; ecrire("eco4-forces", 640, 354, o, "Deux communes : déterminant, ajustement et log-vraisemblance")
def profil(g):
    Z0, y, e = g["Z"], g["Y"]["industrie"], g["ETU"]["industrie"]; L = Z0.profil(y[:, None])[:, 0]; L = L - L.max(); U = lambda q: 78 + (q + .1) * 540; Z = lambda v: 40 - v * 36; o = []; k = (Z0.G > -.1) & (L > -7.3)
    for v in (0, -2, -4, -6): o.append(f'<path d="M78 {Z(v)}H640" stroke="{FIL}"/>' + T(70, Z(v) + 5, moins(v, 0), 15, INK2, "end"))
    for q in (0, .2, .4, .6, .8): o.append(T(U(q), 322, fr(q, 1), 15, INK2, "middle"))
    lo, hi = e["prof"]; h = Z(-1.9207); o += [f'<path d="M{U(lo):.1f} {h}H{U(hi):.1f}" stroke="{ORA}" stroke-width="5"/>', '<path d="M' + "L".join(f"{U(q):.1f} {Z(v):.1f}" for q, v in zip(Z0.G[k][::6], L[k][::6])) + f'" stroke="{VERT}" stroke-width="3.6" fill="none"/>']
    for q in (lo, hi): o.append(f'<path d="M{U(q):.1f} {h}V300" stroke="{ORA}" stroke-width="1.6" stroke-dasharray="4 4"/>' + T(U(q) + (-8 if q == lo else 8), 296, fr(q, 2), 16, ORA, "end" if q == lo else "start", 700))
    o += [f'<circle cx="{U(e["r"]):.1f}" cy="{Z(0)}" r="7" fill="{INK}"/>', T(U(e["r"]), 24, f"sommet : {fr(e['r'], 2)}", 16, INK, "middle", 700), T(U(e["r"]), h + 24, "1,92 sous le sommet", 15, ORA, "middle", 700), T(359, 348, "valeur essayée pour ρ", 16, INK2, "middle")]; ecrire("eco4-profil", 670, 362, o, "Log-vraisemblance profilée de l'emploi industriel et intervalle à 95 %")
def contributions(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; P = {n: ((p[0] - x0) * k, (p[1] - y0) * k) for n, p in zip(g["nom"], f.XY)}
    for q, (n, t, N) in enumerate((("industrie", "Emploi industriel, ρ = 0,52", (("Bechar", "Béchar", 2, 36), ("Alger", "Alger", -56, -4))), ("eau", "Crédits d'eau, ρ = 0,41", (("Illizi", "Illizi", 0, 5), ("Adrar", "Adrar", 0, 5), ("Tamanrasset", "Tamanrasset", 0, 26))))):
        c = g["ETU"][n]["c"]; X, Yy = 14 + q * 440, 56; o.append(T(X, 26, t, 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], c): o.append(f'<path d="{w["d"]}" fill="{DIV[sum(z >= b for b in (-1, -.3, .3, 1))]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
        for v, m, dx, dy in N: x, y = P[v]; i = c[g["nom"].index(v)] > 0; o.append(T(X + x + dx, Yy + y + dy, m, 15, "#FFFFFF" if i else INK, "middle", 700))
    for i, t in enumerate(("−1 et moins", "−1 à −0,3", "−0,3 à 0,3", "0,3 à 1", "1 et plus")): o.append(f'<rect x="{110+i*142}" y="420" width="26" height="18" fill="{DIV[i]}" stroke="#5F7770"/>' + T(143 + i * 142, 434, t, 15, INK2))
    ecrire("eco4-contributions", 880, 452, o, "Contribution de chaque wilaya au score : emploi industriel et crédits d'eau")
def petites(g):
    Z = lambda v: 40 - v * 2600; o = []
    for v in (0, -.02, -.04, -.06, -.08): o.append(f'<path d="M86 {Z(v)}H560" stroke="{INK if v == 0 else FIL}" stroke-width="{2 if v == 0 else 1}"/>' + T(78, Z(v) + 5, moins(v, 2) if v else "0", 15, INK2, "end"))
    for i, (r, q) in enumerate(g["SIM"].items()):
        x = 108 + i * 116
        for j, (k, c) in enumerate((("ml", ORA), ("aj", VERT))): b = q[k] - r; o.append(f'<rect x="{x+j*40}" y="{Z(0)}" width="36" height="{-b*2600:.1f}" fill="{c}"/>')
        o.append(T(x + 38, 26, f"ρ = {fr(r, 1)}", 16, INK, "middle", 700))
    o += [f'<rect x="120" y="278" width="24" height="16" fill="{ORA}"/>', T(152, 291, "vraisemblance", 16, INK2), f'<rect x="320" y="278" width="24" height="16" fill="{VERT}"/>', T(352, 291, "équation ajustée", 16, INK2)]; ecrire("eco4-petites", 580, 308, o, "Biais moyen de la vraisemblance et de l'équation ajustée avec 48 wilayas")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/02.py"))
    forces(); profil(g); contributions(g); petites(g); d = {"v": [np.flatnonzero(l).tolist() for l in g["C"]], "o": np.round(g["Z"].om, 6).tolist(), "e": {}}
    for q, y in g["Y"].items(): u, v = g["Z"].restes(y[:, None]); d["e"][q] = [np.round(u[:, 0], 5).tolist(), np.round(v[:, 0], 5).tolist()]
    (R / "js/eco4-02.json").write_text(json.dumps(d, separators=(",", ":")), encoding="utf8")
