"""Figures du chapitre 4 d'ECO7 et données de son atelier.   python volumes/ECO7/figures/04.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g03", ICI / "03.py"); q3 = importlib.util.module_from_spec(s); s.loader.exec_module(q3)
R, T, INK, INK2, FIL, FOND, ecrire, fr, fond, cadre, ligne = q3.R, q3.T, q3.INK, q3.INK2, q3.FIL, q3.FOND, q3.ecrire, q3.fr, q3.fond, q3.cadre, q3.ligne; OR, BL = "#C9500F", "#25717F"
def cible(g):
    o = [T(14, 26, "Trois archers", 17, g=700)]; X = lambda z: 50 + z * 14.5
    for i, f in enumerate(g["F3"]):
        y = 92 + 66 * i; m = f.mean(); o.append(f'<path d="M50 {y}H370" stroke="{FIL}" stroke-width="2"/>' + T(20, y + 6, "ABC"[i], 17, INK, g=700) + f'<circle cx="{X(m):.1f}" cy="{y}" r="9" fill="{FOND}" stroke="{INK}" stroke-width="2" stroke-dasharray="4 3"/>'); o += [f'<path d="M{X(z):.1f} {y-26}V{y}m-6 -9l6 9l6 -9" fill="none" stroke="{OR}" stroke-width="3"/>' + T(X(z), y + 24, fr(z, 0), 14, INK2, "middle") for z in f]
    o += [f'<path d="M62 284v22m-6 -9l6 9l6 -9" fill="none" stroke="{OR}" stroke-width="3"/>' + T(78, 302, "flèche", 14.5, INK2) + f'<circle cx="160" cy="297" r="9" fill="{FOND}" stroke="{INK}" stroke-width="2" stroke-dasharray="4 3"/>' + T(176, 302, "milieu, pris pour la cible", 14.5, INK2)]
    X, Y = cadre(o, 500, 310, (0, 20), (0, 1), (2, 5, 10, 15, 20), (0, .25, .5, .75, 1), "Variance trouvée, sur la vraie", "flèches par archer", "rapport", 2); t = np.linspace(2, 20, 80); o.append(ligne(X, Y, t, 1 - 1 / t, BL)); o += [f'<circle cx="{X(k)}" cy="{Y(1-1/k):.1f}" r="6" fill="{BL}" stroke="{FOND}"/>' + T(X(k) + (12 if k < 20 else -4), Y(1 - 1 / k) + (20 if k < 20 else 24), n, 15, INK, "start" if k < 20 else "end", 700) for k, n in ((2, "2 flèches : 0,50"), (5, "5 : 0,80"), (20, "20 : 0,95"))]
    ecrire("eco7-cible", 850, 346, o, "Trois archers, et la variance trouvée selon le nombre de flèches")
def biais(g):
    o = []; Ts = (2, 5, 11, 40); P = range(4); S = g["SIM"]
    for x0, by, gy, t, uy, k, f, r in ((60, (.15, .35), (.15, .2, .25, .3, .35), "Écho moyen, vrai : 0,30", "écho ρ", 2, lambda q: q[0], .3), (500, (0, 35), (0, 5, 10, 20, 30), "Fausses étoiles, sans écho", "en %", 0, lambda q: 100 * q[1], 0)):
        X, Y = cadre(o, x0, 310, (-.3, 3.3), by, (), gy, t, "nombre de dates", uy, k); o += [T(X(i), 312, str(a), 14, INK2, "middle") for i, a in zip(P, Ts)]
        for c, m, d in ((OR, "direct", 24), (BL, "corr", -12)): v = [f(S[r, a][m]) for a in Ts]; up = 24 if (r and m == "direct") else -12; o.append(ligne(X, Y, P, v, c) + "".join(f'<circle cx="{X(i):.1f}" cy="{Y(z):.1f}" r="5.5" fill="{c}" stroke="{FOND}"/>' + T(X(i), Y(z) + (24 if m == "corr" and not r else up), fr(z, k), 14.5, c, "middle", 700) for i, z in zip(P, v)))
    o.append(f'<path d="M300 366h26" stroke="{OR}" stroke-width="3"/>' + T(334, 371, "directe", 14.5, INK2) + f'<path d="M420 366h26" stroke="{BL}" stroke-width="3"/>' + T(454, 371, "corrigée", 14.5, INK2)); ecrire("eco7-biais", 850, 384, o, "L'écho moyen et les fausses étoiles, selon le nombre de dates")
def zones(g):
    o = []
    for i, (n, z) in enumerate(g["ZON"].items()): X = 14 + i * 240; o.append(T(X, 26, n, 18, g=700) + T(X, 50, f"{int(z.sum())} wilayas", 15, INK2) + T(X + 200, 50, fr(g["REG"][n][3], 2), 20, "#A03F0A", "end", 700)); fond(o, X, 66, 215, [BL if q else FOND for q in z])
    ecrire("eco7-zones", 960, 296, o, "L'écho que l'on trouve quand il n'y en a pas, sur quatre cartes")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/04.py"))
    cible(g); biais(g); zones(g); Path("js/eco7-04.json").write_text(json.dumps([str(g["zone"][g["code"].index(w["c"])]) for w in q3.q8.f.CARTE["wilayas"]], ensure_ascii=False), encoding="utf8")
