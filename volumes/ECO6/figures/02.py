"""Figures du chapitre 2 d'ECO6 et données de son atelier.   python volumes/ECO6/figures/02.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/02.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
DIV = ["#0B6170", "#8FC3CC", "#F7F9F7", "#F3B08A", "#C9500F"]
S6 = ["#F7F9F7", "#D3E6E9", "#9CC8D0", "#5FA3AE", "#25717F", "#0A3F4A"]; B6 = (.005, .02, .05, .15, .5); L6 = ("moins de 0,005", "0,005 à 0,02", "0,02 à 0,05", "0,05 à 0,15", "0,15 à 0,5", "plus de 0,5")
def tableaux(g):
    o = []; q = np.argsort([p[0] for p in f.XY]); t = 380 / 48
    for j, (n, M) in enumerate((("W : qui est voisin de qui", g["W"]), ("V : qui reçoit de qui, à la fin", g["V"]))):
        X = 14 + j * 440; M = M[np.ix_(q, q)]; o.append(T(X, 26, n, 18, g=700) + f'<rect x="{X}" y="44" width="380" height="380" fill="{S6[0]}" stroke="#5F7770"/>')
        o += [f'<rect x="{X+b*t:.2f}" y="{44+a*t:.2f}" width="{t:.2f}" height="{t:.2f}" fill="{S6[sum(M[a, b] >= z for z in B6)]}"/>' for a in range(48) for b in range(48) if M[a, b] >= B6[0]]
    for i, (c, n) in enumerate(zip(S6, L6)): o.append(f'<rect x="{14+i*142}" y="440" width="22" height="16" fill="{c}" stroke="#5F7770"/>' + T(41 + i * 142, 453, n, 13.5, INK2))
    ecrire("eco6-tableaux", 870, 468, o, "Les matrices W et V des 48 wilayas, rangées d'ouest en est")
def emetteurs(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; K5 = S6[:1] + S6[1:5]; a = g["a"]
    for j, (t, v, B, Q, E, N) in enumerate((("Ce que chaque wilaya envoie", g["col"], (1.7, 1.95, 2.2, 2.5), K5, ("< 1,7", "1,7 à 1,95", "à 2,2", "à 2,5", "> 2,5"), (("El Bayadh", "El Bayadh", 92, 330), ("Bouira", "Bouira", 112, 76), ("Illizi", "Illizi", 408, 250))), ("Où s'arrêtent les promeneurs de Djelfa", 100 * g["th"], (.2, 1, 3, 10), K5, ("< 0,2 %", "0,2 à 1", "1 à 3", "3 à 10", "> 10 %"), (("Djelfa", "Djelfa", 92, 330), ("Ghardaia", "Ghardaïa", 408, 210))))):
        X, Yy = 14 + j * 440, 56; o.append(T(X, 26, t, 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for q, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{q["d"]}" fill="{Q[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>"); P = {n: (X + (p[0] - x0) * k, 56 + (p[1] - y0) * k) for n, p in zip(g["nom"], f.XY)}
        for n, a_, u, y in N: c, b = P[n]; u += X; w = v[g["nom"].index(n)]; o.append(f'<path d="M{c:.0f} {b:.0f}L{u+4 if u < c else u-46} {y-5 if u < c else y-16}" stroke="{INK}" stroke-width="1.2"/><circle cx="{c:.0f}" cy="{b:.0f}" r="3" fill="{INK}" stroke="{FOND}"/>' + T(u, y, f'{a_} ' + (fr(w, 2) if j == 0 else fr(w, 0) + "\u00a0%"), 15, INK, "end", 700))
        for i, n in enumerate(E): o.append(f'<rect x="{X+i*78}" y="418" width="74" height="14" fill="{Q[i]}" stroke="#5F7770"/>' + T(X + i * 78 + 37, 450, n, 14, INK2, "middle"))
    ecrire("eco6-emetteurs", 880, 460, o, "Sommes des colonnes de V, et arrêts des promeneurs partis de Djelfa")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/02.py"))
    tableaux(g); emetteurs(g)
