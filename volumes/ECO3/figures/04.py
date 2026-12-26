"""Figures du chapitre 4 d'ECO3 et données de son atelier.   python volumes/ECO3/figures/04.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, COUL, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.COUL, a.ecrire, a.fr
VERT, BLEU = "#1F6B46", "#2F6FA8"
def residus(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 330 / (y1 - y0); o = []; B = (-30, -10, 10, 30)
    for q, (n, X, t) in enumerate((("pme", g["XU"], "Sans l'analphabétisme"), ("pme2", g["XA"], "Avec l'analphabétisme"))):
        e = 100 * (np.exp(g["pme"] - X @ g["CAS"][n]["bo"]) - 1); U = 16 + q * 440; o.append(T(U, 26, t, 18, g=700) + T(U, 48, f"Moran des résidus : {fr(g['CAS'][n]['mor'], 2)}", 15, INK2) + f'<g transform="translate({U-x0*k:.1f} {62-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], e): o.append(f'<path d="{w["d"]}" fill="{COUL[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
    for i, t in enumerate(("moins de −30 %", "−30 à −10", "−10 à 10", "10 à 30", "30 et plus")): o.append(f'<rect x="{16+i*150}" y="408" width="22" height="16" fill="{COUL[i]}" stroke="#5F7770"/>' + T(44 + i * 150, 421, t, 15, INK2))
    ecrire("eco3-oubli", 850, 438, o, "Résidus de la densité de PME, sans puis avec l'analphabétisme")
def prevoir(g):
    o = []; N = (("pme", "PME, urbanisation seule"), ("pme2", "PME, avec l'analphabétisme"), ("ind", "Industrie, deux variables")); L = (("moyenne du pays", "#B4C2C0"), ("moyenne des voisines", "#4C9560"), ("régression", BLEU), ("SEM", ORA))
    for i, (n, t) in enumerate(N):
        U = 40 + i * 270; o.append(T(U + 112, 296, t, 16, INK, "middle", 700))
        for j, (_, c) in enumerate(L): v = 100 * (np.exp(g["PREV"][n][j]) - 1); h = v * 2.1; o.append(f'<rect x="{U+j*58}" y="{272-h:.1f}" width="50" height="{h:.1f}" fill="{c}"/>' + T(U + j * 58 + 25, 264 - h, f"{v:.0f} %", 15, INK, "middle", 700))
    o.append(f'<path d="M30 272H830" stroke="{INK2}"/>')
    for j, (t, c) in enumerate(L): o.append(f'<rect x="{40+j*190}" y="318" width="18" height="14" fill="{c}"/>' + T(64 + j * 190, 330, t, 15, INK2))
    ecrire("eco3-prevoir", 850, 346, o, "Erreur typique de prévision d'une wilaya manquante, selon quatre méthodes")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/04.py"))
    residus(g); prevoir(g); r = lambda v: [round(float(np.exp(z)), 2) for z in v]
    (R / "js/eco3-04.json").write_text(json.dumps({"pme": {"vrai": r(g["pme"]), "v": r(g["W"] @ g["pme"]), "u": [r(g["PREV"]["pme"][4][:, 0]), r(g["PREV"]["pme"][4][:, 1])], "a": [r(g["PREV"]["pme2"][4][:, 0]), r(g["PREV"]["pme2"][4][:, 1])]}, "ind": {"vrai": r(g["ind"]), "v": r(g["W"] @ g["ind"]), "a": [r(g["PREV"]["ind"][4][:, 0]), r(g["PREV"]["ind"][4][:, 1])]}}, separators=(",", ":")), encoding="utf8")
