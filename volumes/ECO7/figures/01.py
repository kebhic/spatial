"""Figures du chapitre 1 d'ECO7 et données de son atelier.   python volumes/ECO7/figures/01.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g08", ICI.parents[1] / "ECO6/figures/08.py"); q8 = importlib.util.module_from_spec(s); s.loader.exec_module(q8)
f, R, T, INK, INK2, FIL, FOND, ecrire, fr, K5, fond = q8.f, q8.R, q8.T, q8.INK, q8.INK2, q8.FIL, q8.FOND, q8.ecrire, q8.fr, q8.K5, q8.fond
def album(g):
    o = []; B = (5, 10, 15, 25)
    for i, a in enumerate((2003, 2009, 2016, 2022)): v = 1000 * g["PME"][a - 2003] / g["pop"]; X = 14 + i * 240; o.append(T(X, 26, str(a), 18, g=700) + T(X + 52, 26, f"médiane {fr(np.median(v), 1)}", 14, INK2)); fond(o, X, 46, 215, [K5[sum(z >= b for b in B)] for z in v])
    for i, n in enumerate(("< 5", "5 à 10", "10 à 15", "15 à 25", "> 25")): o.append(f'<rect x="{14+i*92}" y="278" width="88" height="14" fill="{K5[i]}" stroke="#5F7770"/>' + T(58 + i * 92, 310, n, 14, INK2, "middle"))
    ecrire("eco7-album", 960, 322, o, "PME pour 1 000 habitants en 2003, 2009, 2016 et 2022")
def annees(g):
    o = []; A = g["AN"]["PME"]
    for x0, v, lo, hi, t, c, st, d in ((60, g["PE"][:, 2], -.6, 0, "Pente de l'analphabétisme", "#C9500F", .2, 1), (500, g["RT"], 0, .5, "Écho ρ du SAR", "#25717F", .1, 1)):
        X = lambda a: x0 + (a - 2003) / 19 * 320; Y = lambda z: 300 - (z - lo) / (hi - lo) * 230; o.append(T(x0 - 46, 26, t, 17, g=700)); z = lo
        while z <= hi + 1e-9: o.append(f'<path d="M{x0} {Y(z):.0f}H{x0+320}" stroke="{FIL}"/>' + T(x0 - 8, Y(z) + 5, fr(z, d) if abs(z) > 1e-9 else "0", 14, INK2, "end")); z += st
        for a in (2003, 2009, 2015, 2022): o.append(T(X(a), 324, str(a), 14, INK2, "middle"))
        o.append('<path d="M' + "L".join(f"{X(a):.1f} {Y(z):.1f}" for a, z in zip(A, v)) + f'" fill="none" stroke="{c}" stroke-width="3"/>' + "".join(f'<circle cx="{X(a):.1f}" cy="{Y(z):.1f}" r="4" fill="{c}" stroke="{FOND}"/>' for a, z in zip(A, v)) + T(X(2003) + 4, Y(v[0]) - 12, fr(v[0], 2), 15, INK, g=700) + T(X(2022), Y(v[-1]) - 12, fr(v[-1], 2), 15, INK, "end", 700))
    ecrire("eco7-annees", 850, 340, o, "La pente et l'écho, estimés année par année")
def pentes(g):
    o = []
    for x0, x, y, t, b, lx, ly in ((60, g["ax"], g["ay"], "Le visage : entre wilayas", g["PEN"]["entre"], 2, 1.2), (500, g["ex"].ravel(), g["ey"].ravel(), "Le reste : une wilaya, une année", g["PEN"]["reste"], 2, 1.2)):
        X = lambda z: x0 + (z + lx) / 2 / lx * 320; Y = lambda z: 300 - (z + ly) / 2 / ly * 230; o.append(T(x0 - 46, 26, t, 17, g=700) + f'<path d="M{x0} {Y(0):.0f}H{x0+320}M{X(0):.0f} 70V300" stroke="{FIL}"/>')
        o += [f'<circle cx="{X(a):.1f}" cy="{Y(c):.1f}" r="{4.5 if len(x) < 99 else 3}" fill="#5FA3AE" fill-opacity="{.85 if len(x) < 99 else .5}" stroke="{FOND}" stroke-width=".6"/>' for a, c in zip(x, y) if abs(a) < lx and abs(c) < ly]
        o += [f'<path d="M{X(-lx):.0f} {Y(-lx*b):.1f}L{X(lx):.0f} {Y(lx*b):.1f}" stroke="#C9500F" stroke-width="3"/>' + T(x0 + 316, 262, f"pente {fr(abs(b), 2)}", 16, "#A03F0A", "end", 700), T(x0 + 160, 334, "crédits d'eau (log, en écart)", 14.5, INK2, "middle")] + [T(x0 - 8, Y(z) + 5, fr(z, 0) if z else "0", 14, INK2, "end") for z in (-1, 0, 1)] + [T(X(z), 316, fr(z, 0) if z else "0", 14, INK2, "middle") for z in (-1, 0, 1)]
    o.append(T(14, 52, "PME (log, en écart)", 14, INK2)); ecrire("eco7-pentes", 850, 346, o, "Crédits d'eau et PME, à deux étages"); print("points hors cadre :", sum(abs(a) >= 2 or abs(c) >= 1.2 for a, c in zip(np.r_[g["ax"], g["ex"].ravel()], np.r_[g["ay"], g["ey"].ravel()])))
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/01.py"))
    album(g); annees(g); pentes(g); i = [g["code"].index(w["c"]) for w in f.CARTE["wilayas"]]; Path("js/eco7-01.json").write_text(json.dumps({k: dict(a0=g["AN"][k][0], y=[[round(float(z[j]), 6) for j in i] for z in L]) for k, L in g["PAN"].items()}), encoding="utf8")
