"""Figures du chapitre 5 d'ECO4 et données de son atelier.   python volumes/ECO4/figures/05.py      Demande numpy et scipy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
from figures import SEQ
VERT, BLEU = "#1F6B46", "#0B6170"
def trois(g):
    U = lambda v: 210 + v * 180; o = [f'<rect x="{U(1)}" y="40" width="{U(2.9)-U(1)}" height="372" fill="#FBE9DF"/>', T(U(1.95), 30, "impossible", 17, ORA, "middle", 700)]
    for v in (0, .5, 1, 1.5, 2, 2.5): o.append(f'<path d="M{U(v)} 40V412" stroke="{INK if v == 1 else FIL}" stroke-width="{2 if v == 1 else 1}"/>' + T(U(v), 436, fr(v, 1), 15, INK2, "middle"))
    for i, (q, t) in enumerate((("PME", "Densité de PME"), ("industrie", "Emploi industriel"), ("eau", "Crédits d'eau"))):
        e = g["ETU"][q]; d = e["WX et W2X"]; y = 74 + i * 124; o.append(T(14, y - 8, t, 17, INK, g=700))
        for k, (n, c, m, b, h) in enumerate((("vraisemblance", VERT, e["ml"], e["ml"] - 1.96 * e["seml"], e["ml"] + 1.96 * e["seml"]), ("doubles m. carrés", ORA, d["r"], d["r"] - 1.96 * d["se"], d["r"] + 1.96 * d["se"]), ("Anderson-Rubin", BLEU, None, *d["bords"]))):
            z = y + 14 + k * 27; o.append(T(188, z + 5, n, 15, c, "end") + f'<path d="M{U(b):.1f} {z}H{U(h):.1f}" stroke="{c}" stroke-width="6" stroke-linecap="round"/>' + (f'<circle cx="{U(m):.1f}" cy="{z}" r="8" fill="#FFFFFF" stroke="{c}" stroke-width="3.4"/>' if m else ""))
    ecrire("eco4-trois5", 750, 450, o, "Trois études, trois intervalles : vraisemblance, doubles moindres carrés, Anderson-Rubin")
def levier(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 430 / (y1 - y0); B = (.5, 1.5, 3, 6); e = g["PART"]; o = [T(16, 28, "Part de chaque wilaya dans le levier", 18, g=700), f'<g transform="translate({16-x0*k:.1f} {46-y0*k:.1f}) scale({k:.4f})">']
    for w, z in zip(f.CARTE["wilayas"], e): o.append(f'<path d="{w["d"]}" fill="{SEQ[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.3"/>')
    o.append("</g>"); P = {n: (16 + (p[0] - x0) * k, 46 + (p[1] - y0) * k) for n, p in zip(g["nom"], f.XY)}
    u, v = P["Tamanrasset"]; i, j = (g["nom"].index(n) for n in ("Tamanrasset", "Tindouf")); o += [T(u, v, "Tamanrasset", 15, "#FFFFFF", "middle", 700), T(u, v + 19, f"{e[i]:.0f} %", 15, "#FFFFFF", "middle", 700)]; u, v = P["Tindouf"]; o += [f'<path d="M{u:.0f} {v:.0f}L62 {v+92:.0f}" stroke="{ORA}" stroke-width="1.6"/><circle cx="{u:.0f}" cy="{v:.0f}" r="4.5" fill="{ORA}"/>', T(10, v + 110, "Tindouf : " + f"{e[j]:.0f} %", 16, INK, g=700)]
    for i, t in enumerate(("moins de 0,5 %", "0,5 à 1,5 %", "1,5 à 3 %", "3 à 6 %", "6 % et plus")): o.append(f'<rect x="500" y="{230+i*32}" width="26" height="20" fill="{SEQ[i]}" stroke="#5F7770"/>' + T(536, 246 + i * 32, t, 16, INK2))
    ecrire("eco4-levier", 680, 490, o, "Part de chaque wilaya dans le signal des instruments, emploi industriel")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/05.py"))
    trois(g); levier(g); u = g["urb"]; (R / "js/eco4-05.json").write_text(json.dumps({"o": np.round(g["Z"].om, 6).tolist(), "x": np.round((u - u.mean()) / u.std(), 5).tolist()}, separators=(",", ":")), encoding="utf8")
