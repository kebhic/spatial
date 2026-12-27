"""Figures du chapitre 7 d'ECO4 et données de son atelier.   python volumes/ECO4/figures/07.py      Demande numpy et scipy."""
import contextlib, importlib.util, io, json, math, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
from figures import SEQ
VERT, BLEU = "#1F6B46", "#0B6170"; CH = ["#FDF6F1", "#F9D9C6", "#F3B08A", "#E07B3E", "#A63F08"]
def voixecho(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; u = g["ETU"]["PME"]["u"]; e = g["echos"](g["W"], g["ETU"]["PME"]["ml"][0]); q = np.quantile(e, (.2, .4, .6, .8))
    for j, (t, v, B, S, L) in enumerate((("Taille des chocs (carré du résidu)", u, (.25, .75, 1.5, 3), CH, ("< 0,25", "0,25-0,75", "0,75-1,5", "1,5-3", "3 et plus")), ("Force de l'écho, ρ = 0,25", e, q, SEQ, ("faible", "", "moyen", "", "fort")))):
        X, Yy = 14 + j * 440, 56; o.append(T(X, 26, t, 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{S[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
        for i, n in enumerate(L): o.append(f'<rect x="{X+i*82}" y="418" width="78" height="14" fill="{S[i]}" stroke="#5F7770"/>' + T(X + i * 82 + 39, 450, n, 14, INK2, "middle"))
    ecrire("eco4-voixecho", 880, 460, o, "Densité de PME : taille des chocs et force de l'écho, par wilaya")
def villages(g):
    U = lambda v: 150 + (v - .34) * 2100; o = []
    for v in (.35, .4, .45, .5, .55): o.append(f'<path d="M{U(v):.0f} 40V400" stroke="{INK if v == .5 else FIL}" stroke-width="{2 if v == .5 else 1}"/>' + T(U(v), 424, fr(v, 2), 15, INK2, "middle"))
    o.append(T(U(.5), 28, "vraie valeur", 15, INK, "middle", 700))
    for i, (q, t) in enumerate((("mêmes variances", "Personne n'est agité"), ("villages 4 fois plus agités", "Villages agités"), ("villes 4 fois plus agitées", "Villes agitées"))):
        y = 70 + i * 118; o.append(T(8, y - 8, t, 17, INK, g=700))
        for k, (n, c, z) in enumerate((("vraisemblance", VERT, "ml"), ("moments, ch. 6", BLEU, "gmm"), ("robustes", ORA, "rob"))): m, d, _ = g["VIL"][.3, q][z]; d *= .6745; v = y + 14 + k * 26; o.append(T(134, v + 5, n, 15, c, "end") + f'<path d="M{U(m-d):.1f} {v}H{U(m+d):.1f}" stroke="{c}" stroke-width="6" stroke-linecap="round"/><circle cx="{U(m):.1f}" cy="{v}" r="8" fill="#FFFFFF" stroke="{c}" stroke-width="3.4"/>')
    ecrire("eco4-villages", 660, 438, o, "Villes et villages : médiane et moitié centrale des estimations de l'influence")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/07.py"))
    voixecho(g); villages(g); L = np.linalg.pinv(g["XL"]); I = [2, 4, 1, 3]; y = g["Y"]; ps = [[round(math.degrees(v), 5) for v in g["pts"][c]] for c in g["c5"]["code"]]
    d = {"p": ps, "l": np.round(L[I], 6).tolist(), "e": {q: np.round(y[q] - g["XL"] @ (L @ y[q]), 6).tolist() for q in y}, "b": {q: np.round((L @ y[q])[I], 4).tolist() for q in y}}; (R / "js/eco4-07.json").write_text(json.dumps(d, separators=(",", ":")), encoding="utf8")
