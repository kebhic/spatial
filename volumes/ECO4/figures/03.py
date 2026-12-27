"""Figures du chapitre 3 d'ECO4 et données de son atelier.   python volumes/ECO4/figures/03.py      Demande numpy et scipy."""
import contextlib, importlib.util, io, json, math, os, re, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
from figures import SEQ
VERT, BLEU = "#1F6B46", "#0B6170"; moins = lambda v, k=1: fr(v, k).replace("-", "−")
def part(g):
    B = (.12, .145, .17, .2); x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = [T(14, 26, "48 wilayas", 18, g=700), T(454, 26, "922 carreaux de 50 km", 18, g=700), f'<g transform="translate({14-x0*k:.1f} {50-y0*k:.1f}) scale({k:.4f})">']
    for w, z in zip(f.CARTE["wilayas"], g["PART"][.9]): o.append(f'<path d="{w["d"]}" fill="{SEQ[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
    o.append("</g>"); q = g["CAR"][50]; Q, Z = q["Q"], q["Z"]; S = Z.C.toarray() / np.sqrt(np.outer(Z.d, Z.d)); w, U = np.linalg.eigh(S); p = -(U ** 2 @ np.log(1 - .9 * w)); l, c = np.nonzero(Q >= 0); h = 340 / (l.max() - l.min() + 1)
    for i, j, z in zip(l, c, p): o.append(f'<rect x="{454+(j-c.min())*h:.1f}" y="{50+(l.max()-i)*h:.1f}" width="{h:.2f}" height="{h:.2f}" fill="{SEQ[sum(z >= b for b in B)]}" stroke="#FFFFFF" stroke-width=".5"/>')
    for i, t in enumerate(("moins de 0,12", "0,12 à 0,145", "0,145 à 0,17", "0,17 à 0,20", "0,20 et plus")): o.append(f'<rect x="{50+i*160}" y="414" width="26" height="18" fill="{SEQ[i]}" stroke="#5F7770"/>' + T(83 + i * 160, 428, t, 15, INK2))
    ecrire("eco4-part", 880, 446, o, "Part de chaque territoire dans le log-déterminant, rho = 0,9")
def courbes(g):
    U = lambda q: 78 + q * 520; Z = lambda v: 34 - v * 26; t = np.linspace(0, .97, 98); o = []; om, t48 = g["om"], g["t48"]
    for v in (0, -2, -4, -6, -8, -10): o.append(f'<path d="M78 {Z(v)}H600" stroke="{FIL}"/>' + T(70, Z(v) + 5, moins(v, 0), 15, INK2, "end"))
    for q in (0, .2, .4, .6, .8): o.append(T(U(q), 326, fr(q, 1), 15, INK2, "middle"))
    L = [("2 termes", ORA, "2 5", g["serie"](t[:, None], t48[:2])), ("4 termes", ORA, "", g["serie"](t[:, None], t48[:4])), ("Chebyshev 2", BLEU, "9 5", np.array([g["cheb2"](q, 48, t48[1]) for q in t])), ("exact", INK, "", np.log(1 - t[:, None] * om).sum(1))]
    for n, c, d, y in L: o.append('<path d="M' + "L".join(f"{U(q):.1f} {Z(v):.1f}" for q, v in zip(t, y)) + f'" stroke="{c}" stroke-width="{4 if n == "exact" else 2.6}" fill="none" stroke-dasharray="{d}"/>' + T(U(.97) + 8, Z(y[-1]) + 5, n, 16, c, g=700))
    o.append(T(338, 352, "valeur de ρ", 16, INK2, "middle")); ecrire("eco4-courbes", 710, 366, o, "Log-déterminant des 48 wilayas : exact et approché")
def temps():
    D = [[None if v == "-" else float(v) for v in re.findall(r": .*? (-|[\d.]+) ; factorisation ([\d.]+) ; .*exactes ([\d.]+) ; hasard ([\d.]+)", l)[0]] + [int(re.search(r"(\d+) carreaux", l)[1])] for l in (ICI.parent / "code/03-temps.txt").read_text(encoding="utf8").splitlines() if "valeurs propres " in l and "carreaux" in l]
    U = lambda n: 96 + 150 * math.log10(n / 800); Z = lambda v: 300 - 62 * math.log10(v / .001); o = []
    for v, t in ((.001, "0,001 s"), (.01, "0,01 s"), (.1, "0,1 s"), (1, "1 s"), (10, "10 s")): o.append(f'<path d="M90 {Z(v):.0f}H540" stroke="{FIL}"/>' + T(82, Z(v) + 5, t, 15, INK2, "end"))
    for d in D: o.append(T(U(d[4]), 326, f"{d[4]:,}".replace(",", "\u202f"), 15, INK2, "middle"))
    for j, n, c, e in ((0, "valeurs propres", ORA, (-12, -4, "end")), (1, "factorisation, un ρ", VERT, (12, 14, "start")), (3, "hasard, tous les ρ", BLEU, (12, -4, "start"))):
        P = [(U(d[4]), Z(max(d[j], .001)), d[j]) for d in D if d[j]]; o.append('<path d="M' + "L".join(f"{x:.1f} {y:.1f}" for x, y, _ in P) + f'" stroke="{c}" stroke-width="3" fill="none"/>' + "".join(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5" fill="{c}"/>' for x, y, _ in P)); x, y, _ = P[-1]; o.append(T(x + (12), y + e[1], n, 16, c, g=700))
    o.append(T(315, 354, "nombre de carreaux", 16, INK2, "middle")); ecrire("eco4-temps", 720, 368, o, "Durée d'un calcul selon le nombre de carreaux")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/03.py"))
    part(g); courbes(g); temps(); (R / "js/eco4-03.json").write_text(json.dumps({"v": [np.flatnonzero(l).tolist() for l in g["C48"]], "o": np.round(g["om"], 7).tolist()}, separators=(",", ":")), encoding="utf8")
