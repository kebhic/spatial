"""Figures du chapitre 1 d'ECO3 et données de son atelier.   python volumes/ECO3/figures/01.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
from figures import SEQ
VERT = "#1F6B46"
def carte(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 400 / (y1 - y0); B = (5, 8, 13, 20); o = [T(16, 28, "Emplois industriels pour 1 000 habitants, 2014", 18, g=700), f'<g transform="translate({16-x0*k:.1f} {46-y0*k:.1f}) scale({k:.4f})">']
    for w, z in zip(f.CARTE["wilayas"], g["ind"]): o.append(f'<path d="{w["d"]}" fill="{SEQ[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.3"/>')
    o.append("</g>")
    for i, t in enumerate(("moins de 5", "5 à 8", "8 à 13", "13 à 20", "20 et plus")): o.append(f'<rect x="470" y="{120+i*34}" width="26" height="20" fill="{SEQ[i]}" stroke="#5F7770"/>' + T(506, 136 + i * 34, t, 16, INK2))
    ecrire("eco3-industrie", 640, 460, o, "Emplois industriels pour 1 000 habitants par wilaya, 2014")
def arbre(g):
    P = {"GNS": (450, 46), "SAC": (150, 190), "SDM": (450, 190), "SDEM": (750, 190), "SAR": (150, 340), "SEM": (450, 340), "SLX": (750, 340), "linéaire": (450, 486)}; D = {("GNS", "SAC"): .55, ("GNS", "SDEM"): .55, ("SAC", "SEM"): .27, ("SDM", "SAR"): .27, ("SDM", "SLX"): .27, ("SDEM", "SEM"): .27}; o = []; e = []
    for (h, b), q in g["TAILLE"].items():
        (x, y), (u, v) = P[h], P[b]; non = q[2] < .05; t = D.get((h, b), .5); c = ORA if non else VERT
        o.append(f'<path d="M{x} {y}L{u} {v}" stroke="{c}" stroke-width="{2.4 if non else 4}" {"stroke-dasharray=%s7 6%s" % (chr(34), chr(34)) if non else ""}/>'); X, Y = x + t * (u - x), y + t * (v - y); e.append(f'<rect x="{X-31:.0f}" y="{Y-12:.0f}" width="62" height="24" fill="{FOND}"/>' + T(X, Y + 5, "p = " + fr(q[2], 3 if q[2] < .01 else 2), 14, c, "middle", 700))
    o += e
    for m, (x, y) in P.items(): w = 150 if m == "linéaire" else 122; o.append(f'<rect x="{x-w/2}" y="{y-29}" width="{w}" height="58" rx="4" fill="{FOND}" stroke="{INK}" stroke-width="{3 if m in ("SLX", "SAR") else 1.5}"/>' + T(x, y - 3, "Linéaire" if m == "linéaire" else m, 18, INK, "middle", 700) + T(x, y + 18, f"AIC {fr(g['E'][m]['aic'])}", 14, INK2, "middle"))
    o += [f'<path d="M30 470H78" stroke="{VERT}" stroke-width="4"/>', T(88, 475, "on peut descendre", 15, INK2), f'<path d="M30 498H78" stroke="{ORA}" stroke-width="2.4" stroke-dasharray="7 6"/>', T(88, 503, "descente refusée", 15, INK2)]; ecrire("eco3-descente", 900, 526, o, "Descendre la famille des modèles : descentes acceptées et refusées")
def effets(g):
    E = g["E"]; L = sorted(E, key=lambda m: -E[m]["aic"]); X = lambda v: 150 + v * 26; o = []; pc = lambda m: 100 * (1 - np.exp(E[m]["total"][1] / 10))
    for v in (0, 5, 10, 15, 20): o.append(f'<path d="M{X(v)} 24V{40+len(L)*36}" stroke="{FIL}"/>' + T(X(v), 62 + len(L) * 36, f"{v} %", 15, INK2, "middle"))
    for i, m in enumerate(L):
        y = 32 + i * 36; ok = m not in ("linéaire", "SEM"); c = VERT if ok else ORA; o.append(T(136, y + 19, "Linéaire" if m == "linéaire" else m, 17, INK, "end", 700) + f'<rect x="{X(0)}" y="{y}" width="{pc(m)*26:.1f}" height="26" fill="{c}"/>' + T(X(pc(m)) + 8, y + 19, fr(pc(m)) + " %", 16, c, g=700))
    ecrire("eco3-totaux", 740, 76 + len(L) * 36, o, "Effet total d'un point d'analphabétisme, selon huit modèles")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/01.py"))
    carte(g); arbre(g); effets(g); C = g["C"]
    (R / "js/eco3-01.json").write_text(json.dumps({"v": [[int(j) for j in np.flatnonzero(c)] for c in C], "m": {m: [round(float(v), 4) for v in (q["rho"], q["lam"], q["b"][2], q["theta"][1], q["L"], q["aic"])] + [q["k"]] for m, q in g["E"].items()}}, separators=(",", ":")), encoding="utf8")
