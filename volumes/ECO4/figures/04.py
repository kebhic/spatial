"""Figures du chapitre 4 d'ECO4 et données de son atelier.   python volumes/ECO4/figures/04.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
VERT = "#1F6B46"; DIV = ["#0B6170", "#8FC3CC", "#F7F9F7", "#F3B08A", "#C9500F"]
def lois(g):
    U = lambda v: 190 + (v - 40) * 6.6; o = []; L = list(g["S400"].items())
    for v in (40, 60, 80, 100): o.append(f'<path d="M{U(v)} 44V{60+len(L)*44}" stroke="{FIL}"/>' + T(U(v), 82 + len(L) * 44, f"{v} %", 15, INK2, "middle"))
    o.append(f'<path d="M{U(95)} 44V{60+len(L)*44}" stroke="{INK}" stroke-width="2"/>' + T(U(95), 34, "annoncé : 95 %", 15, INK, "middle", 700))
    for i, (n, q) in enumerate(L):
        y = 72 + i * 44; o.append(T(176, y + 6, n[0].upper() + n[1:], 17, INK, "end", 700) + f'<path d="M{U(q["cs"][0]):.1f} {y}H{U(q["cov"][0]):.1f}" stroke="{FIL}" stroke-width="3"/><circle cx="{U(q["cs"][0]):.1f}" cy="{y}" r="8" fill="{ORA}"/><circle cx="{U(q["cov"][0]):.1f}" cy="{y}" r="8" fill="{VERT}"/>')
    b = 116 + len(L) * 44; o += [f'<circle cx="210" cy="{b-5}" r="8" fill="{VERT}"/>', T(226, b, "influence ρ", 16, INK2), f'<circle cx="370" cy="{b-5}" r="8" fill="{ORA}"/>', T(386, b, "variance des chocs", 16, INK2)]; ecrire("eco4-lois", 640, b + 16, o, "Part des intervalles à 95 % qui sont justes selon la loi des chocs")
def fragile(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; P = {n: ((p[0] - x0) * k, (p[1] - y0) * k) for n, p in zip(g["nom"], f.XY)}
    for q, (n, t) in enumerate((("industrie", "Emploi industriel, au départ ρ = 0,52"), ("PME", "Densité de PME, au départ ρ = 0,25"))):
        d = g["FRAG"][n] - g["ETU"][n]["r"]; X, Yy = 14 + q * 440, 56; o.append(T(X, 26, t, 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], d): o.append(f'<path d="{w["d"]}" fill="{DIV[sum(z >= b for b in (-.15, -.05, .05, .15))]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>"); v = g["FRAG"][n][g["nom"].index("Alger")]; x, y = P["Alger"]; o.append(T(X + x - 66, Yy + y - 2, f"Alger : {fr(v, 2)}", 15, INK, "middle", 700))
        v = g["FRAG"][n][g["nom"].index("Ghardaia")]; x, y = P["Ghardaia"]; o.append(f'<circle cx="{X+x:.0f}" cy="{Yy+y:.0f}" r="4" fill="#FFFFFF"/>' + T(X + 356, Yy + 44, f"Ghardaïa : {fr(v, 2).replace('-', '−')}", 15, INK, "middle", 700) + f'<path d="M{X+x:.0f} {Yy+y:.0f}L{X+330} {Yy+52}" stroke="{INK}" stroke-width="1.2"/>')
    for i, t in enumerate(("baisse ≥ 0,15", "0,05 à 0,15", "moins de 0,05", "0,05 à 0,15", "hausse ≥ 0,15")): o.append(f'<rect x="{70+i*158}" y="420" width="26" height="18" fill="{DIV[i]}" stroke="#5F7770"/>' + T(103 + i * 158, 434, t, 15, INK2))
    ecrire("eco4-fragile", 880, 452, o, "Influence estimée quand la valeur d'une seule wilaya est multipliée par 10")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/04.py"))
    lois(g); fragile(g); Z = g["Z"]; rd = lambda m: np.round(m, 5).tolist(); d = {"o": np.round(Z.om, 6).tolist(), "m": rd(Z.M), "k": rd(Z.M @ Z.W), "e": {q: [rd(Z.M @ y), rd(Z.M @ (Z.W @ y)), round(float(g["ETU"][q]["m"][0]), 4)] for q, y in g["Y"].items()}}
    (R / "js/eco4-04.json").write_text(json.dumps(d, separators=(",", ":")), encoding="utf8")
