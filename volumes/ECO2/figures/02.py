"""Figures du chapitre 2 et données de son atelier.   python volumes/ECO2/figures/02.py      Aucun module à installer."""
import json, math, sys
from pathlib import Path
ICI = Path(__file__).resolve().parent; sys.path.insert(0, str(ICI.parents[2] / "outils"))
import figures as F
from figures import T, INK, INK2, FIL, FOND, ORA, BLEU, SEQ, R
g = json.loads((R / "donnees/algerie/wilayas_48.geojson").read_text(encoding="utf8"))["features"]
TOUT = {f["properties"]["code"]: f for f in g}
def forme(code, k, x0, y0):
    """Contour dessiné et centre. Projection locale : longitudes réduites par cos(36°), suffisante à cette échelle."""
    ge = TOUT[code]["geometry"]; po = [ge["coordinates"]] if ge["type"] == "Polygon" else ge["coordinates"]
    pr = lambda p: ((p[0] * math.cos(math.radians(36)) - x0) * k, (y0 - p[1]) * k); d = []; best = (0, 0, 0)
    for p in po:
        a = [pr(q) for q in p[0]]; s = cx = cy = 0
        for (x, y), (u, v) in zip(a, a[1:] + a[:1]): c = x * v - u * y; s += c; cx += (x + u) * c; cy += (y + v) * c
        if abs(s) > best[0]: best = (abs(s), cx / 3 / s, cy / 3 / s)
        b = [a[0]]
        for q in a:
            if math.dist(q, b[-1]) > 1.1: b.append(q)
        if abs(s) > 20: d.append("M" + "L".join(f"{x:.1f} {y:.1f}" for x, y in b) + "Z")
    return "".join(d), best[1], best[2]
def sauver(nom, *a):
    F.ecrire(nom, *a)
def lien(p, q, c=ORA, w=2.6): return f'<path d="M{p[0]:.1f} {p[1]:.1f}L{q[0]:.1f} {q[1]:.1f}" stroke="{c}" stroke-width="{w}"/>'
def point(p, c=INK, r=6): return f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="{r}" fill="{c}"/>'
def halo(x, y, s, t=16, a="middle", g=700, c=INK): return T(x, y, s, t, FOND, a, g, f'stroke="{FOND}" stroke-width="5" stroke-linejoin="round"') + T(x, y, s, t, c, a, g)

def trois():
    k, x0, y0 = 170, 3.62 * .809 - .16, 37.06; o = []; P = {}
    for c, col in (("15", SEQ[1]), ("06", SEQ[2]), ("18", SEQ[1])):
        d, x, y = forme(c, k, x0, y0); P[c] = (x, y); o.append(f'<path d="{d}" fill="{col}" stroke="#5F7770"/>')
    o += [lien(P["15"], P["06"]), lien(P["06"], P["18"])] + [point(p) for p in P.values()]
    for c, n, v in (("15", "Tizi Ouzou", "22,0 %"), ("06", "Béjaïa", "24,2 %"), ("18", "Jijel", "21,1 %")): x, y = P[c]; o.append(halo(x, y - 14, n) + halo(x, y + 26, v, 14, g=400))
    print("trois", P); sauver("eco2-trois", 470, 200, o, "Tizi Ouzou, Béjaïa et Jijel, reliées dans cet ordre")

def grille():
    o = []; N = "ABCD"; Y = [10, 12, 20, 30]
    for m, (t, L) in enumerate((("Tour : un côté commun", [(0, 1), (0, 2), (1, 3), (2, 3)]), ("Reine : un côté ou un coin", [(0, 1), (0, 2), (1, 3), (2, 3), (0, 3), (1, 2)]))):
        X = 40 + m * 330; o.append(T(X, 26, t, 17, g=700)); P = [(X + 60 + 120 * (i % 2), 105 + 120 * (i // 2)) for i in range(4)]
        for i, (x, y) in enumerate(P): o.append(f'<rect x="{x-60}" y="{y-60}" width="120" height="120" fill="{SEQ[[0,1,2,3][i]]}" stroke="#5F7770"/>')
        o += [lien(P[a], P[b]) for a, b in L] + [point(p) for p in P]
        for i, (x, y) in enumerate(P): o.append(halo(x - 46, y - 38, N[i], 18, "start") + halo(x + 48, y + 50, str(Y[i]), 15, "end", 400))
    sauver("eco2-grille", 650, 310, o, "Grille de quatre territoires : voisins au sens de la tour et de la reine")

NOMS = [("06", "Béjaïa", 24.2), ("10", "Bouira", 22.4), ("15", "Tizi Ouzou", 22.0), ("19", "Sétif", 22.2), ("34", "Bordj Bou Arreridj", 22.7)]
L5 = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 4), (3, 4)]
def cinq():
    k, x0, y0 = 205, 2.585, 37.04; o = []; P = []; J = []
    for c, n, v in NOMS:
        d, x, y = forme(c, k, x0, y0); P.append((x, y)); o.append(f'<path d="{d}" fill="{SEQ[1]}" stroke="#5F7770"/>'); J.append({"n": n, "v": v, "d": d, "x": round(x, 1), "y": round(y, 1)})
    o += [lien(P[a], P[b]) for a, b in L5] + [point(p) for p in P]
    for (c, n, v), (x, y) in zip(NOMS, P): o.append(halo(x, y - 13, "B. B. Arreridj" if c == "34" else n, 15) + halo(x, y + 24, f"{v:.1f}".replace(".", ",") + " %", 13, g=400))
    d = [sum(i in l for l in L5) for i in range(5)]; X, Y0, s = 590, 74, 52
    o.append(T(X, 26, "La matrice W : plus la case est foncée, plus le voisin pèse", 15, g=700))
    for i in range(5):
        o.append(T(X - 10, Y0 + i * s + 31, ["Béjaïa", "Bouira", "Tizi Ouzou", "Sétif", "B. B. A."][i], 14, INK2, "end") + T(X + i * s + 26, Y0 - 9, ["Béj.", "Bou.", "T. O.", "Sét.", "BBA"][i], 13, INK2, "middle"))
        for j in range(5):
            l = (min(i, j), max(i, j)) in L5 and i != j; t = f"1/{d[i]}" if l else "0"
            o.append(f'<rect x="{X+j*s}" y="{Y0+i*s}" width="{s}" height="{s}" fill="{SEQ[{4:1,3:2,2:3}[d[i]]] if l else FOND}" stroke="{FIL}"/>' + T(X + j * s + 26, Y0 + i * s + 32, t, 16, (FOND if d[i] == 2 else INK) if l else INK2, "middle", 700 if l else 400))
    print("cinq", [(round(a), round(b)) for a, b in P]); sauver("eco2-cinq", 990, 360, o, "Cinq wilayas, leurs frontières communes et la matrice W")
    (R / "js/eco2-02.json").write_text(json.dumps({"t": J, "l": L5}, ensure_ascii=False, separators=(",", ":")), encoding="utf8")
if __name__ == "__main__": trois(); grille(); cinq()
