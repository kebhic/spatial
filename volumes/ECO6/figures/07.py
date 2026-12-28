"""Figures du chapitre 7 d'ECO6.   python volumes/ECO6/figures/07.py      Demande numpy."""
import contextlib, importlib.util, io, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g04", ICI / "04.py"); q4 = importlib.util.module_from_spec(s); s.loader.exec_module(q4)
f, R, T, INK, INK2, FIL, FOND, ecrire, fr, K5 = q4.f, q4.R, q4.T, q4.INK, q4.INK2, q4.FIL, q4.FOND, q4.ecrire, q4.fr, q4.K5
def film(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 215 / (y1 - y0); o = []; j = g["nom"].index("Djelfa"); _, _, _, F, q = g["VIT"][.6]; B = (.5, 2, 8, 30)
    for i, (S, t) in enumerate(((q[0], "Année 0"), (q[2], "Année 2"), (q[5], "Année 5"), (F, "À la fin"))):
        X = 14 + i * 236; v = 100 * S[:, j] / F[j, j]; o.append(T(X, 26, t, 17, g=700) + T(X + 78, 26, f"Djelfa : {fr(v[j], 0)}", 14, INK2) + f'<g transform="translate({X-x0*k:.1f} {44-y0*k:.1f}) scale({k:.4f})">'); o += [f'<path d="{w["d"]}" fill="{K5[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="2"/>' for w, z in zip(f.CARTE["wilayas"], v)]; o.append("</g>")
    for i, n in enumerate(("< 0,5", "0,5 à 2", "2 à 8", "8 à 30", "> 30")): o.append(f'<rect x="{14+i*100}" y="276" width="96" height="14" fill="{K5[i]}" stroke="#5F7770"/>' + T(62 + i * 100, 308, n, 14, INK2, "middle"))
    o.append(T(524, 288, "100 = l'effet final à Djelfa", 14, INK2)); ecrire("eco6-film", 950, 320, o, "Un changement durable à Djelfa, année par année")
def temps(g):
    o = [T(14, 26, "Trois vitesses, la même fin", 17, g=700)]; X = lambda t: 60 + t / 30 * 330; Y = lambda p: 330 - p / 100 * 260
    for z in (0, 25, 50, 75, 100): o.append(f'<path d="M60 {Y(z):.0f}H390" stroke="{FIL}"/>' + T(52, Y(z) + 5, str(z), 14, INK2, "end"))
    for t in (0, 10, 20, 30): o.append(T(X(t), 352, str(t), 14, INK2, "middle"))
    for (t, c, px) in ((.3, "#0A3F4A", 14), (.6, "#5FA3AE", 8), (.9, "#C9500F", 19)): v = g["VIT"][t][0]; n = np.linspace(0, 30, 121); o.append('<path d="M' + "L".join(f"{X(a):.1f} {Y(100*(1-v**a)):.1f}" for a in n) + f'" fill="none" stroke="{c}" stroke-width="3"/>' + T(X(px) + 10, 62 if t == .3 else Y(100 * (1 - v ** px)) + 16, f"inertie {fr(t, 1)}", 15, "#A03F0A" if t == .9 else "#25717F" if t == .6 else c, g=700))
    o += [T(60, 52, "% du chemin parcouru", 14.5, INK2), T(225, 376, "années", 14.5, INK2, "middle"), T(480, 26, "PME : 1 % de plus chaque année", 17, g=700)]; X = lambda t: 520 + t / 40 * 300; Y = lambda p: 330 - p / 16 * 260; P = g["PME"]; M, a, c = g["PER"]["2003-2022"]
    for z in (0, 4, 8, 12, 16): o.append(f'<path d="M520 {Y(z):.0f}H820" stroke="{FIL}"/>' + T(512, Y(z) + 5, str(z), 14, INK2, "end"))
    for t in (0, 10, 20, 30): o.append(T(X(t), 352, str(t), 14, INK2, "middle"))
    LT = 1 / (1 - M.som); n = np.linspace(0, 40, 161); pt = lambda d: "M" + "L".join(f"{X(u):.1f} {Y(LT*(1-P['g']**u)):.1f}" for u in d); o += [f'<path d="{pt(n[n <= 19])}" fill="none" stroke="#C9500F" stroke-width="3.5"/>', f'<path d="{pt(n[n >= 19])}" fill="none" stroke="#C9500F" stroke-width="3" stroke-dasharray="7 5"/>', f'<path d="M{X(19):.0f} 70V330" stroke="{INK}" stroke-dasharray="3 4"/>' + T(X(19) - 6, 86, "fin des données", 14, INK, "end")]
    b, h = 1 / (1 - a), 1 / (1 - c); o += [f'<path d="M838 {Y(b):.1f}V{Y(h):.1f}" stroke="#0A3F4A" stroke-width="6"/><circle cx="838" cy="{Y(LT):.1f}" r="6" fill="{FOND}" stroke="#0A3F4A" stroke-width="3"/>', T(850, Y(h) + 6, f"{h:.0f}", 15, INK, g=700), T(850, Y(LT) + 5, f"{LT:.0f}", 15, INK, g=700), T(850, Y(b) + 6, f"{b:.0f}", 15, INK, g=700), T(842, 352, "la fin", 14, INK2, "middle"), T(520, 52, "% de PME en plus", 14.5, INK2), T(670, 376, "années", 14.5, INK2, "middle")]; ecrire("eco6-temps", 890, 390, o, "La vitesse de l'effet, et le long terme des PME")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/07.py"))
    film(g); temps(g)
