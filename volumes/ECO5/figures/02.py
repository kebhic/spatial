"""Figures du chapitre 2 d'ECO5 et données de son atelier.   python volumes/ECO5/figures/02.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
DIV = ["#0B6170", "#8FC3CC", "#F7F9F7", "#F3B08A", "#C9500F"]
VERT = "#1F6B46"
def collines(g):
    GR, o = g["GR"], []; X, Yy = (lambda r: 90 + (r + .5) * 500), (lambda v: 300 - v * 42)
    o += [f'<path d="M{X(-.5)} {Yy(v)}H{X(.95)}" stroke="{FIL}"/>' + T(80, Yy(v) + 5, fr(v, 0).replace("-", "−"), 15, INK2, "end") for v in (-2, 0, 2, 4, 6)] + [T(X(r), 418, fr(r, 1).replace("-", "−") if r else "0", 15, INK2, "middle") for r in (-.4, -.2, 0, .2, .4, .6, .8)]
    o += [f'<path d="M{X(0)} 30V395" stroke="{INK}" stroke-width="1"/>', f'<path d="M{X(-.5)} {Yy(1.92):.1f}H{X(.95)}" stroke="{INK}" stroke-width="2"/>', T(X(-.5) + 4, Yy(1.92) - 8, "seuil", 15, INK, g=700), T(90, 22, "Gain de log-vraisemblance", 15, INK2), T(X(.225), 444, "paramètre : ρ ou λ", 15, INK2, "middle"), T(X(0) + 12, Yy(0) + 22, "le pied", 15, INK, g=700)]
    e = g["ETU"]["industrie", "deux variables"]
    for k, c, d, V, n, x, y in (("lag", ORA, e["dr"], e["T"] + e["D"], "influence (SAR)", .60, 5.75), ("err", VERT, e["dl"], e["T"], "erreurs (SEM)", .40, 3.85)):
        C = g["COL"]["industrie", k][0]; P = lambda f: " ".join(f"{X(r):.1f},{Yy(v):.1f}" for r, v in f if -2.2 <= v and -.5 <= r <= .95)
        o += [f'<polyline points="{P(zip(GR[::5], C[::5]))}" fill="none" stroke="{c}" stroke-width="4"/>', f'<polyline points="{P((r, d * r - V * r * r / 2) for r in GR[::5])}" fill="none" stroke="{c}" stroke-width="2.4" stroke-dasharray="8 6"/>', T(X(x), Yy(y), n, 17, c, g=700)]
    o.append(f'<circle cx="{X(0)}" cy="{Yy(0)}" r="6" fill="{INK}"/>'); ecrire("eco5-collines", 840, 456, o, "Deux collines de vraisemblance et les paraboles posées au pied, emploi industriel")
def pente(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; B = (-.6, -.12, .12, .6)
    for j, (t, v, N) in enumerate((("Morceau des erreurs", g["PART"][0], (("Alger", 118, 76, "end"), ("Constantine", 412, 118, "end"))), ("Morceau des caractéristiques voisines", g["PART"][1], (("Béjaïa", 412, 118, "end"), ("Béchar", 112, 150, "end"))))):
        X, Yy = 14 + j * 440, 56; o.append(T(X, 26, t, 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{DIV[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
        for i, n in enumerate(("< −0,6", "", "", "", "> 0,6")): o.append(f'<rect x="{X+i*76}" y="418" width="72" height="14" fill="{DIV[i]}" stroke="#5F7770"/>' + T(X + i * 76 + 36, 450, n, 14, INK2, "middle"))
        P = {n: (X + (p[0] - x0) * k, 56 + (p[1] - y0) * k) for n, p in zip(g["nom"], f.XY)}
        for n, u, y, q in N:
            m = {"Béjaïa": "Bejaia", "Béchar": "Bechar"}.get(n, n); a, b = P[m]; u += j * 440; o.append(f'<path d="M{a:.0f} {b:.0f}L{u+4 if a > u else u-34} {y-5 if a > u else y-15}" stroke="{INK}" stroke-width="1.2"/><circle cx="{a:.0f}" cy="{b:.0f}" r="3" fill="{INK}"/>' + T(u, y, f'{n} {fr(v[g["nom"].index(m)], 1).replace("-", "−")}', 15, INK, q, 700))
    ecrire("eco5-pente", 880, 460, o, "Emploi industriel : part de chaque wilaya dans les deux morceaux de la pente vers le SAR")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/02.py"))
    collines(g); pente(g); X = g["XL"][:, 1:]; X = (X - X.mean(0)) / X.std(0); y = g["Y"]["industrie"]; b = np.linalg.lstsq(np.column_stack([np.ones(48), X[:, :2]]), y, rcond=None)[0]; e = y - np.column_stack([np.ones(48), X[:, :2]]) @ b
    (R / "js/eco5-02.json").write_text(json.dumps({"x": np.round(X.T, 5).tolist(), "y": {q: np.round(v, 5).tolist() for q, v in g["Y"].items()}, "om": np.round(np.sort(g["om"]), 6).tolist(), "b": np.round(b, 4).tolist(), "s": round(float(np.sqrt((e * e).mean())), 4)}, separators=(",", ":")), encoding="utf8")
