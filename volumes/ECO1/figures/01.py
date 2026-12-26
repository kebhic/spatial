"""Figures du chapitre 1 d'ECO1 et données de son atelier.   python volumes/ECO1/figures/01.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy, sys
from pathlib import Path
ICI = Path(__file__).resolve().parent; R = ICI.parents[2]
s = importlib.util.spec_from_file_location("f03", R / "volumes/ECO2/figures/03.py"); f = importlib.util.module_from_spec(s); s.loader.exec_module(f)
from figures import T, INK, INK2, FIL, FOND, ORA, SEQ, ecrire
VERT = "#1F6B46"; COUL = ["#4C9560", "#A9D0A0", "#F7F9F7", "#F2B48C", "#C9500F"]; BORNES = (-5, -2, 2, 5); fr = lambda x, d=1: f"{x:.{d}f}".replace(".", ",").replace("-", "−")
def cinq():
    x, y = [1, 3, 2, 3, 1], [14, 17, 14, 15, 10]; X = lambda v: 50 + (v - .5) * 105; Y = lambda v: 260 - (v - 9) * 24; o = [T(20, 26, "La régression : y = 10 + 2x", 17, g=700)]
    o.append(f'<path d="M50 50V260H350" fill="none" stroke="{INK2}"/><path d="M{X(.7)} {Y(11.4)}L{X(3.3)} {Y(16.6)}" stroke="{INK}" stroke-width="2.4"/>')
    for v in (1, 2, 3): o.append(T(X(v), 280, str(v), 14, INK2, "middle"))
    for v in (10, 12, 14, 16): o.append(T(42, Y(v) + 5, str(v), 14, INK2, "end"))
    for n, a, b in zip("ABCDE", x, y):
        c = ORA if b > 10 + 2 * a else VERT if b < 10 + 2 * a else INK2; dx = -20 if n == "D" else 14; o.append(f'<path d="M{X(a)} {Y(b)}V{Y(10+2*a)}" stroke="{c}" stroke-width="2.4" stroke-dasharray="4 3"/><circle cx="{X(a)}" cy="{Y(b)}" r="7" fill="{c}"/>' + T(X(a) + (14 if n != "D" else 14), Y(b) + 5, n, 15, INK, g=700))
    o.append(T(420, 26, "Les résidus, le long de la route", 17, g=700) + f'<path d="M450 160H810" stroke="{FIL}" stroke-width="5"/>')
    for i, (n, e) in enumerate(zip("ABCDE", (2, 1, 0, -1, -2))):
        u = 450 + i * 90; c = ORA if e > 0 else VERT if e < 0 else INK2
        if e: o.append(f'<rect x="{u-18}" y="{160-max(e,0)*38}" width="36" height="{abs(e)*38}" fill="{c}"/>')
        o.append(f'<circle cx="{u}" cy="160" r="12" fill="{INK}"/>' + T(u, 165, n, 14, FOND, "middle", 700) + T(u, 160 - e * 38 + (-10 if e >= 0 else 22) - (10 if e == 0 else 0), ("+" if e > 0 else "") + fr(e, 0), 16, c if e else INK2, "middle", 700))
    o.append(T(420, 280, "Positifs à gauche, négatifs à droite : ils se suivent.", 14, INK2)); ecrire("eco1-cinq", 840, 298, o, "Cinq villes : droite de régression et résidus le long de la route")
def main():
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/01.py"))
    RES, SIM = g["RES"], g["SIM"]; x0, y0, x1, y1 = f.CARTE["boite"]; k = 400 / (y1 - y0); o = []
    for m, (n, t) in enumerate((("urbanisation", "Avec l'urbanisation"), ("urbanisation et zones", "Avec l'urbanisation et les zones"))):
        r = RES[n]; X = 16 + m * 480; o.append(T(X, 26, t, 18, g=700) + T(X, 48, f"Moran des résidus : {fr(r[4][0], 3)}", 15, INK2) + f'<g transform="translate({X-x0*k:.1f} {66-y0*k:.1f}) scale({k:.4f})">')
        for w, e in zip(f.CARTE["wilayas"], r[2]): o.append(f'<path d="{w["d"]}" fill="{COUL[sum(e >= b for b in BORNES)]}" stroke="#5F7770" stroke-width="1.3"/>')
        o.append("</g>")
    for i, t in enumerate(("moins de −5", "−5 à −2", "−2 à 2", "2 à 5", "5 et plus")): o.append(f'<rect x="{16+i*140}" y="484" width="22" height="16" fill="{COUL[i]}" stroke="#5F7770"/>' + T(44 + i * 140, 497, t, 14, INK2))
    ecrire("eco1-residus", 960, 512, o, "Résidus de deux régressions de l'analphabétisme, 48 wilayas")
    d = [0, .3, .5, .7, .9]; X = lambda v: 70 + v * 480; Y = lambda v: 270 - v * 460; o = [T(20, 26, "Pente jugée « significative » alors qu'il n'y a aucun lien", 17, g=700)]
    for v in (0, .1, .2, .3, .4, .5): o.append(f'<path d="M70 {Y(v)}H520" stroke="{FIL}"/>' + T(62, Y(v) + 5, f"{100*v:.0f} %", 14, INK2, "end"))
    o.append(f'<path d="M70 {Y(.05)}H520" stroke="{VERT}" stroke-width="2.5" stroke-dasharray="7 5"/>' + T(526, Y(.05) + 5, "attendu : 5 %", 14, VERT, g=700) + f'<path d="M{"L".join(f"{X(v):.1f} {Y(SIM[v][0]):.1f}" for v in d)}" fill="none" stroke="{ORA}" stroke-width="3"/>')
    for v in d: o.append(f'<circle cx="{X(v):.1f}" cy="{Y(SIM[v][0]):.1f}" r="5.5" fill="{ORA}"/>' + (T(X(v) - 10, Y(SIM[v][0]) - 12, f"{100*SIM[v][0]:.0f} %", 15, ORA, "end" if v else "start", 700) if v > .4 else "") + T(X(v), 292, fr(v, 1), 14, INK2, "middle"))
    o.append(T(295, 314, "dépendance entre voisines, ρ", 14, INK2, "middle")); ecrire("eco1-faux", 640, 326, o, "Fréquence des fausses pentes significatives selon la dépendance spatiale")
    (R / "js/eco1-01.json").write_text(json.dumps([{"b": [round(float(v), 3) for v in r[0]], "r2": round(float(r[3]), 3), "e": [round(float(v), 3) for v in r[2]]} for r in (RES[k] for k in ("moyenne seule", "urbanisation", "urbanisation et zones"))], separators=(",", ":")), encoding="utf8")
if __name__ == "__main__": cinq(); main()
