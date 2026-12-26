"""Figures du chapitre 5.   python volumes/ECO2/figures/05.py      Aucun module à installer."""
import csv, importlib.util, json
from pathlib import Path
ICI = Path(__file__).resolve().parent
s = importlib.util.spec_from_file_location("f03", ICI / "03.py"); f = importlib.util.module_from_spec(s); s.loader.exec_module(f)
from figures import T, INK, INK2, FIL, FOND, ORA, SEQ, R, ecrire
VERT = "#1F6B46"
def reseau():
    P = {"A": (60, 210), "B": (190, 90), "C": (380, 120), "D": (470, 215)}; o = [T(20, 26, "Le réseau", 17, g=700)]
    o.append(f'<path d="M60 210Q210 285 380 120" fill="none" stroke="{INK2}" stroke-width="2.4" stroke-dasharray="7 5"/>' + f.f.halo(245, 236, "40 km", 15, g=700, c=INK2))
    for a, b, k, dx, dy in (("A", "B", 10, -26, -4), ("B", "C", 15, 0, -14), ("C", "D", 5, 26, -6)):
        p, q = P[a], P[b]; o.append(f.f.lien(p, q, VERT, 4) + f.f.halo((p[0] + q[0]) / 2 + dx, (p[1] + q[1]) / 2 + dy, f"{k} km", 15, g=700, c=VERT))
    for n, (x, y) in P.items(): o.append(f'<circle cx="{x}" cy="{y}" r="15" fill="{INK}"/>' + T(x, y + 6, n, 16, FOND, "middle", 700))
    X, Y, s = 600, 78, 50; o.append(T(X, 26, "Plus courts trajets (km)", 17, g=700)); D = [[0, 10, 25, 30], [10, 0, 15, 20], [25, 15, 0, 5], [30, 20, 5, 0]]
    for i in range(4):
        o.append(T(X - 10, Y + i * s + 31, "ABCD"[i], 15, INK2, "end") + T(X + i * s + 25, Y - 8, "ABCD"[i], 15, INK2, "middle"))
        for j in range(4):
            h = {i, j} == {0, 2}; o.append(f'<rect x="{X+j*s}" y="{Y+i*s}" width="{s}" height="{s}" fill="{SEQ[2] if h else FOND}" stroke="{FIL}"/>' + T(X + j * s + 25, Y + i * s + 31, str(D[i][j]), 16, INK, "middle", 700 if h else 400))
    ecrire("eco2-reseau", 830, 296, o, "Quatre villes reliées par quatre routes et la matrice des plus courtes distances")
def cartes():
    d = json.loads((R / "js/eco2-05.json").read_text(encoding="utf8")); x0, y0, x1, y1 = f.CARTE["boite"]; k = 400 / (y1 - y0); o = []
    A = [tuple(int(r[c]) - 1 for c in ("code_i", "code_j")) for r in csv.DictReader((R / "donnees/algerie/liaisons_aeriennes_2014.csv").open(encoding="utf8"))]
    for m, (t, u) in enumerate((("Par la route", "routes principales, fichier simplifié"), ("Par avion, 2014", f"{len(A)} liaisons entre wilayas"))):
        X = 16 + m * 480; tr = lambda p: (X + (p[0] - x0) * k, 84 + (p[1] - y0) * k); g = f'<g transform="translate({X-x0*k:.1f} {84-y0*k:.1f}) scale({k:.4f})">'
        o.append(T(X, 26, t, 18, g=700) + T(X, 48, u, 15, INK2) + g + f'<path d="{f.CARTE["pays"]}" fill="{SEQ[0]}" stroke="#5F7770" stroke-width="2"/></g>')
        if m == 0: o.append(g + f'<path d="{"".join(e[3] for e in d["e"])}" fill="none" stroke="{VERT}" stroke-width="2.4"/></g>')
        else:
            for a, b in A: p, q = tr(f.XY[a]), tr(f.XY[b]); o.append(f'<path d="M{p[0]:.1f} {p[1]:.1f}L{q[0]:.1f} {q[1]:.1f}" stroke="{ORA if 10 in (a, b) else VERT}" stroke-width="{2.4 if 10 in (a, b) else 1.1}"/>')
        for i in range(48):
            v = m == 0 or any(i in l for l in A); p = tr(f.XY[i]); o.append(f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="3.2" fill="{INK if v else FOND}" stroke="{INK}" stroke-width="1.1"/>')
    o.append(T(16, 512, "À droite : en orange, les liaisons de Tamanrasset ; cercle vide, wilaya sans liaison dans le fichier.", 14, INK2))
    ecrire("eco2-routes", 960, 526, o, "Le réseau routier principal et les liaisons aériennes entre wilayas")
def commerce():
    P = ["DZA", "MAR", "TUN", "LBY", "MRT", "FRA", "ITA", "ESP"]; N = ["Algérie", "Maroc", "Tunisie", "Libye", "Mauritanie", "France", "Italie", "Espagne"]; F = [[0] * 8 for _ in P]
    for r in csv.DictReader((R / "donnees/commerce/flux_2006.csv").open(encoding="utf8")): F[P.index(r["origine"])][P.index(r["destination"])] = float(r["flux"])
    X, Y, w, h = 130, 84, 86, 40; o = [T(20, 26, "À qui chaque pays vend-il ? Parts en %, chaque ligne fait 100", 17, g=700)]
    for i in range(8):
        o.append(T(X - 10, Y + i * h + 26, N[i], 15, INK, "end", 700 if i == 0 else 400) + T(X + i * w + w / 2, Y - 10, N[i], 14, INK2, "middle"))
        for j in range(8):
            v = 100 * F[i][j] / sum(F[i]); c = FOND if v < 1 else SEQ[min(4, int(v / 14))]
            o.append(f'<rect x="{X+j*w}" y="{Y+i*h}" width="{w}" height="{h}" fill="{c}" stroke="{FIL}"/>' + T(X + j * w + w / 2, Y + i * h + 26, "–" if i == j else f"{v:.1f}".replace(".", ","), 15, FOND if v >= 42 else INK, "middle", 700 if v >= 10 else 400))
    o.append(f'<path d="M{X+5*w} {Y-30}V{Y+8*h}M{X-105} {Y+5*h}H{X+8*w}" stroke="{ORA}" stroke-width="2"/>'); ecrire("eco2-commerce", 840, 420, o, "Parts des exportations de huit pays entre eux en 2006")
if __name__ == "__main__": reseau(); cartes(); commerce()
