"""Figures du chapitre 6 d'ECO4 et données de son atelier.   python volumes/ECO4/figures/06.py      Demande numpy et scipy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
VERT, BLEU = "#1F6B46", "#0B6170"; DIV = ["#0B6170", "#8FC3CC", "#F7F9F7", "#F3B08A", "#C9500F"]
def temoins(g):
    U = lambda v: 280 + v * 220; o = [f'<rect x="{U(1)}" y="40" width="{U(1.98)-U(1)}" height="376" fill="#FBE9DF"/>', T(U(1.49), 30, "impossible", 17, ORA, "middle", 700)]
    for v in (-.5, 0, .5, 1, 1.5): o.append(f'<path d="M{U(v)} 40V416" stroke="{INK if v == 1 else FIL}" stroke-width="{2 if v == 1 else 1}"/>' + T(U(v), 440, fr(v, 1).replace("-", "−"), 15, INK2, "middle"))
    for i, (q, t) in enumerate((("PME", "Densité de PME"), ("industrie", "Emploi industriel"), ("eau", "Crédits d'eau"))):
        e = g["ETU"][q]; y = 74 + i * 124; o.append(T(14, y - 8, t, 17, INK, g=700))
        for k, (n, c, z) in enumerate((("la carte", VERT, "carte"), ("le signal", ORA, "signal"), ("les deux", BLEU, "tout"))):
            m, d = e[z]; v = y + 14 + k * 27; o.append(T(130, v + 5, n, 15, c, "end") + f'<path d="M{U(m-1.96*d):.1f} {v}H{U(m+1.96*d):.1f}" stroke="{c}" stroke-width="6" stroke-linecap="round"/><circle cx="{U(m):.1f}" cy="{v}" r="8" fill="#FFFFFF" stroke="{c}" stroke-width="3.4"/>')
    ecrire("eco4-temoins", 730, 454, o, "Influence selon le témoin de la carte, le témoin du signal, et les deux ensemble")
def silence(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; Z, W, y = g["Z"], g["W"], g["Y"]["industrie"]; r = g["ETU"]["industrie"]["carte"][0]
    for q, v in enumerate((0, r)):
        e = Z.M @ (y - v * W @ y); e /= np.sqrt(e @ e / 45); X, Yy = 14 + q * 440, 56; o.append(T(X, 26, ("Sans rien retirer, ρ = 0" if q == 0 else f"Réglage de la carte, ρ = {fr(v, 2)}"), 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], e): o.append(f'<path d="{w["d"]}" fill="{DIV[sum(z >= b for b in (-1, -.35, .35, 1))]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
    for i, t in enumerate(("moins de −1", "−1 à −0,35", "−0,35 à 0,35", "0,35 à 1", "1 et plus")): o.append(f'<rect x="{70+i*158}" y="420" width="26" height="18" fill="{DIV[i]}" stroke="#5F7770"/>' + T(103 + i * 158, 434, t, 15, INK2))
    ecrire("eco4-silence", 880, 452, o, "Résidus de l'emploi industriel, en écarts-types, pour deux réglages de l'influence")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/06.py"))
    temoins(g); silence(g); Z, W = g["Z"], g["W"]; rd = lambda m: np.round(m, 5).tolist(); u = g["c5"]["urb"]; x = (u - u.mean()) / u.std(); S = g["MOM"](W, np.column_stack([np.ones(48), x])).quad([W]); c = lambda q: float(np.sum(q.M * W.T) / (q.n - q.k))
    d = {"x": rd(x), "c": [c(Z), c(S)], "t": [float(Z.T[0, 0]), float(S.T[0, 0])], "e": {q: [rd(Z.M @ y), rd(Z.M @ W @ y), rd(Z.K.T @ y), rd(Z.K.T @ W @ y)] for q, y in g["Y"].items()}}; (R / "js/eco4-06.json").write_text(json.dumps(d, separators=(",", ":")), encoding="utf8")
