"""Figures du chapitre 8 d'ECO1 et données de son atelier.   python volumes/ECO1/figures/08.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI / "01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
from figures import SEQ
VERT, BLEU = "#1F6B46", "#2F6FA8"; BAS = ["#C9500F", "#E58A57", "#F2B48C", "#FBE3D3", "#FFFFFF"]
def cartes(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 330 / (y1 - y0); o = []
    for q, (t, u, v, B, l, P) in enumerate((("Baisse des créations, de 2019 à 2020", "créations pour 1 000 PME", g["y"], (-30, -20, -15, -10), ("−30 et −", "−30 à −20", "−20 à −15", "−15 à −10", "> −10"), BAS), ("Urbanisation, 2008", "en % de la population", g["urb"], (50, 60, 70, 80), ("< 50", "50 à 60", "60 à 70", "70 à 80", "80 et +"), SEQ))):
        U = 16 + q * 470; o.append(T(U, 26, t, 18, g=700) + T(U, 48, u, 15, INK2) + f'<g transform="translate({U-x0*k:.1f} {62-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{P[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>"); p = 88 if q == 0 else 76
        for i, t in enumerate(l): o.append(f'<rect x="{U+i*p}" y="410" width="16" height="16" fill="{P[i]}" stroke="#5F7770"/>' + T(U + 20 + i * p, 423, t, 13, INK2))
    ecrire("eco1-crise", 890, 440, o, "Baisse du taux de création de PME en 2020 et urbanisation, par wilaya")
def foret(g):
    C = g["CON"]; K = list(C); L = [("Calcul principal", g["PRI"], ORA)] + [(t, C[k], VERT) for t, k in (("Pondéré par les PME", K[1]), ("Sans le Sud", K[3]), ("Avec les voisines", K[5]), ("Erreurs spatiales, frontières", K[7]), ("Erreurs spatiales, 5 proches", K[8]))] + [("Placebo : 2019 moins 2017", C[K[0]], BLEU), ("Rebond : 2021 moins 2020", g["REB"], BLEU)]
    X = lambda v: 300 + (v + 6) / 11 * 500; o = [f'<rect x="{X(-6)}" y="40" width="{X(-5)-X(-6)}" height="{len(L)*36+14}" fill="#F2B48C" fill-opacity=".45"/>', T(X(-6), 26, "effet jugé important", 15, ORA, g=700)]
    y1 = 54 + len(L) * 36
    for v in range(-6, 6): o.append(f'<path d="M{X(v):.1f} 40V{y1}" stroke="{INK if v == 0 else FIL}" stroke-width="{1.5 if v == 0 else .7}"/>' + (T(X(v), y1 + 22, str(v).replace("-", "−"), 15, INK2, "middle") if v % 2 == 0 or v == -5 else ""))
    for i, (t, (b, e), c) in enumerate(L):
        y = 64 + i * 36; o.append(T(286, y + 5, t, 16, INK, "end", 700 if i == 0 else 400) + f'<path d="M{X(b-2.01*e):.1f} {y}H{X(b+2.01*e):.1f}" stroke="{c}" stroke-width="{5 if i == 0 else 3}"/><circle cx="{X(b):.1f}" cy="{y}" r="{8 if i == 0 else 6}" fill="{c}"/>')
    o.append(T(X(-.5), y1 + 46, "pente pour 10 points d'urbanisation, avec son intervalle à 95 %", 15, INK2, "middle")); ecrire("eco1-foret", 830, y1 + 58, o, "Le calcul principal et ses contrôles")
def chemins(g):
    t = np.sort(np.abs(g["tv"]).ravel()); X = lambda v: 40 + v / 3.2 * 720; o = [T(40, 26, f"{t.size} calculs possibles avec les mêmes données", 17, g=700), f'<path d="M{X(2.02):.1f} 44V236" stroke="{ORA}" stroke-width="2.4" stroke-dasharray="7 5"/>' + T(X(2.02) + 8, 62, "seuil de 5 %", 15, ORA, g=700), f'<path d="M40 236H760" stroke="{INK2}"/>']; H = {}
    for v in t: b = int(v / .1); H[b] = H.get(b, 0) + 1; c = ORA if v > 2.02 else VERT; o.append(f'<circle cx="{X(.1*b+.05):.1f}" cy="{228-(H[b]-1)*13}" r="6" fill="{c}"/>')
    for v in (0, 1, 2, 3): o.append(T(X(v), 256, str(v), 15, INK2, "middle"))
    o.append(T(400, 278, "taille du t de Student, sans son signe", 15, INK2, "middle")); ecrire("eco1-chemins", 800, 290, o, "Répartition des t de Student de toutes les combinaisons")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/08.py"))
    cartes(g); foret(g); chemins(g); d = lambda v: [round(float(q), 4) for q in v]
    (R / "js/eco1-08.json").write_text(json.dumps({"y": [d(v) for v in g["RESU"].values()], "x": [d(v) for v in g["VAR"].values()], "sud": [int(v) for v in g["sud"]]}, separators=(",", ":")), encoding="utf8")
