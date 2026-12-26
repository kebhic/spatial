"""Figures du chapitre 5 d'ECO1 et données de son atelier.   python volumes/ECO1/figures/05.py      Demande numpy."""
import contextlib, importlib.util, io, json, math, os, runpy
from pathlib import Path
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI / "01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
from figures import SEQ
VERT, BLEU = "#1F6B46", "#2F6FA8"
def lac(L):
    o = []
    for q, (n, x, t) in enumerate((("regroupées", (1, 1, 1, -1, -1, -1), "Pente trouvée : 3"), ("alternées", (1, -1, 1, -1, 1, -1), "Pente trouvée : −1"))):
        U = 40 + q * 440; X, Y = U + 190, 190; o += [T(U, 28, f"Villes {n}", 18, g=700), T(U, 50, t + " (vraie valeur : 2)", 16, ORA, g=700), f'<ellipse cx="{X}" cy="{Y}" rx="86" ry="62" fill="#DCE9EE" stroke="{FIL}"/>', T(X, Y + 6, "lac", 16, INK2, "middle")]
        P = [(X + 138 * math.cos(math.radians(-120 + 60 * i)), Y + 106 * math.sin(math.radians(-120 + 60 * i))) for i in range(6)]; o.append(f'<path d="M{"L".join(f"{u:.0f} {v:.0f}" for u, v in P)}Z" fill="none" stroke="{INK2}" stroke-width="2"/>')
        for (u, v), n_, c, y in zip(P, "ABCDEF", x, L[n][1]): o.append(f'<circle cx="{u:.0f}" cy="{v:.0f}" r="25" fill="{SEQ[3] if c > 0 else FOND}" stroke="{INK}" stroke-width="1.8"/>' + T(u, v + 6, f"{y:.0f}", 18, "#FFFFFF" if c > 0 else INK, "middle", 700) + T(u + (36 if u > X else -36), v + 6, n_, 15, INK2, "middle", 700))
    o += [f'<circle cx="52" cy="342" r="10" fill="{SEQ[3]}" stroke="{INK}"/>', T(70, 347, "x = 1", 15, INK2), f'<circle cx="152" cy="342" r="10" fill="{FOND}" stroke="{INK}"/>', T(170, 347, "x = −1", 15, INK2), T(260, 347, "dans le cercle : y", 15, INK2)]
    ecrire("eco1-lac", 880, 362, o, "Six villes autour d'un lac, avec les mêmes valeurs de x rangées de deux façons")
def residus(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; B = (-1.5, -.5, .5, 1.5)
    for q, (t, e, s) in enumerate((("Densité de 2003 seule", g["R1"][2], "Moran : 0,31"), ("Avec l'analphabétisme", g["R2"][2], "Moran : 0,19"))):
        U = 16 + q * 430; o.append(T(U, 26, t, 18, g=700) + T(U, 48, s, 15, INK2) + f'<g transform="translate({U-x0*k:.1f} {62-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], e): o.append(f'<path d="{w["d"]}" fill="{a.COUL[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
    for i, t in enumerate(("moins de −1,5", "−1,5 à −0,5", "−0,5 à 0,5", "0,5 à 1,5", "1,5 et plus")): o.append(f'<rect x="{16+i*140}" y="420" width="22" height="16" fill="{a.COUL[i]}" stroke="#5F7770"/>' + T(44 + i * 140, 433, t, 14, INK2))
    ecrire("eco1-pme", 860, 450, o, "Croissance des PME : écart entre la croissance observée et la croissance prévue, en points par an")
def intervalles(g):
    o = []; L = (("moindres carrés", g["R2"][0], g["R2"][1], 2.014, ORA), ("Conley, 300 km", g["R2"][0], g["CO"], 1.96, BLEU), ("erreurs spatiales", g["S"][2], g["S"][3], 1.96, VERT))
    for q, (t, k, lo, hi, pas) in enumerate((("Effet de la densité de 2003", 1, -3.2, .4, 1), ("Effet de l'analphabétisme", 2, -.21, .03, .1))):
        U = 190 + q * 350; X = lambda v: U + (v - lo) / (hi - lo) * 270; o.append(T(U, 28, t, 17, g=700)); o.append(f'<path d="M{X(0):.1f} 44V190" stroke="{INK}" stroke-width="1.6" stroke-dasharray="6 5"/>')
        for i in range(4):
            v = -pas * i
            if v >= lo: o.append(f'<path d="M{X(v):.1f} 190v6" stroke="{INK2}"/>' + T(X(v), 214, fr(v, 0 if q == 0 or not v else 1).replace("−0", "0") if not v else fr(v, 0 if q == 0 else 1), 15, INK2, "middle"))
        o.append(f'<path d="M{U} 190H{U+270}" stroke="{INK2}"/>')
        for i, (n, b, s, c, col) in enumerate(L):
            y = 66 + i * 46; o.append(f'<path d="M{X(b[k]-c*s[k]):.1f} {y}H{X(b[k]+c*s[k]):.1f}" stroke="{col}" stroke-width="4"/><circle cx="{X(b[k]):.1f}" cy="{y}" r="7.5" fill="{col}"/>')
            if q == 0: o.append(T(176, y + 5, n, 16, col, "end", 700))
    ecrire("eco1-effets", 830, 228, o, "Deux effets sur la croissance des PME, avec leur intervalle à 95 %, selon trois méthodes")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/05.py"))
    lac(g["LAC"]); residus(g); intervalles(g); z = lambda v: [round(float(q), 4) for q in (v - v.mean()) / v.std()]
    (R / "js/eco1-05.json").write_text(json.dumps({"urb": z(g["urb"]), "ana": z(g["ana"])}, separators=(",", ":")), encoding="utf8")
