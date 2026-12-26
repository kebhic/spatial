"""Figures du chapitre 10 d'ECO3 et données de son atelier.   python volumes/ECO3/figures/10.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, ecrire = a.f, a.R, a.T, a.INK, a.INK2, a.ecrire
from figures import SEQ
VERT = "#1F6B46"
def arbre():
    o = []; F = ["GNS", "SDM", "SAC", "SAR", "SDEM", "SLX", "SEM", "linéaire"]; X = [62 + i * 108 for i in range(8)]
    P = {(): (440, 46), (1,): ((X[1] + X[2]) / 2, 138), (0,): ((X[5] + X[6]) / 2, 138)}
    for i, k in enumerate(((1, 1), (1, 0), (0, 1), (0, 0))): P[k] = ((X[2 * i] + X[2 * i + 1]) / 2, 230)
    for i in range(8): P[(1 - i // 4, 1 - i // 2 % 2, 1 - i % 2)] = (X[i], 326)
    for k, (x, y) in P.items():
        if k: u, v = P[k[:-1]]; c, t, d = (VERT, "oui", "") if k[-1] else (INK2, "non", ' stroke-dasharray="5 4"'); m, n = (u + x) / 2, (v + y) / 2; o.append(f'<path d="M{u} {v+20}L{x} {y-20}" stroke="{c}" stroke-width="2" fill="none"{d}/><rect x="{m-20:.0f}" y="{n-11:.0f}" width="40" height="20" fill="#F7F9F7"/>' + T(m, n + 5, t, 15, c, "middle", 700))
    for k, (x, y) in P.items():
        if len(k) < 3: t = ("Le résultat des voisins agit-il sur le mien ?", "Et leurs caractéristiques ?", "Une cause cachée ?")[len(k)]; w = (380, 220, 168)[len(k)]; o.append(f'<rect x="{x-w/2}" y="{y-20}" width="{w}" height="40" rx="6" fill="#FFFFFF" stroke="{INK2}" stroke-width="1.4"/>' + T(x, y + 6, t, 17 if len(k) < 2 else 16, INK, "middle", 400 if k else 700))
        else: n = F[X.index(x)]; o.append(f'<rect x="{x-48}" y="{y-20}" width="96" height="40" rx="6" fill="{"#F6D3BF" if n in ("GNS", "SAC") else SEQ[1]}" stroke="{INK2}"/>' + T(x, y + 6, n, 17, INK, "middle", 700))
    o.append(T(440, 376, "En orange : modèles qui demandent des centaines de territoires.", 15, INK2, "middle")); ecrire("eco3-arbre", 880, 390, o, "Trois questions pour choisir un modèle spatial")
def questions(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 196 / (y1 - y0); o = []
    for q, (n, t) in enumerate((("PME", "Densité de PME"), ("industrie", "Emploi industriel"), ("ANSEJ", "Projets ANSEJ"), ("eau", "Crédits d'eau"))):
        v = g["Y"][n]; b = np.quantile(v, (.2, .4, .6, .8)); U = 10 + q * 222; o.append(T(U, 26, t, 17, g=700) + f'<g transform="translate({U-x0*k:.1f} {38-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{SEQ[sum(z >= c for c in b)]}" stroke="#5F7770" stroke-width="1.8"/>')
        o.append("</g>")
    for i in range(5): o.append(f'<rect x="{360+i*34}" y="254" width="34" height="16" fill="{SEQ[i]}" stroke="#5F7770"/>')
    o += [T(350, 267, "plus faibles", 15, INK2, "end"), T(540, 267, "plus fortes, par habitant", 15, INK2)]; ecrire("eco3-questions", 890, 284, o, "Quatre variables par habitant : PME, emploi industriel, projets ANSEJ et crédits d'eau")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/10.py"))
    arbre(); questions(g); (R / "js/eco3-10.json").write_text(json.dumps({"v": [np.flatnonzero(l).tolist() for l in g["C"]]}, separators=(",", ":")), encoding="utf8")
