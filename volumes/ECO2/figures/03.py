"""Figures du chapitre 3 et données de son atelier.   python volumes/ECO2/figures/03.py      Aucun module à installer."""
import csv, importlib.util, json, math
from pathlib import Path
ICI = Path(__file__).resolve().parent
s = importlib.util.spec_from_file_location("f02", ICI / "02.py"); f = importlib.util.module_from_spec(s); s.loader.exec_module(f)
from figures import T, INK, INK2, FIL, FOND, ORA, BLEU, SEQ, R, ecrire
PTS = list(csv.DictReader((R / "donnees/algerie/points_48.csv").open(encoding="utf8")))
CARTE = json.loads((R / "js/carte.json").read_text(encoding="utf8"))
def km(a, b):
    (l1, p1), (l2, p2) = [(math.radians(x), math.radians(y)) for x, y in (a, b)]
    return 2 * 6371 * math.asin(math.sqrt(math.sin((p2 - p1) / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin((l2 - l1) / 2) ** 2))
def plan(lon, lat):
    """Même projection que js/carte.json (équivalente, centrée en 3°E 28°N, 1 unité = 2 km), formule de la sphère."""
    l, p, c = math.radians(lon - 3), math.radians(lat), math.radians(28)
    k = math.sqrt(2 / (1 + math.sin(c) * math.sin(p) + math.cos(c) * math.cos(p) * math.cos(l))) * 6371 / 2
    return k * math.cos(p) * math.sin(l), -k * (math.cos(c) * math.sin(p) - math.sin(c) * math.cos(p) * math.cos(l))
Q = [(float(p["lon_ville"]), float(p["lat_ville"])) for p in PTS]; XY = [plan(*q) for q in Q]
D = [[km(a, b) for b in Q] for a in Q]
def triangle():
    P = {"A": (70, 250), "C": (250, 250), "B": (250, 10 + 0)}; P["B"] = (250, 250 - 240 * .8); P["C"] = (70 + 180 * .8, 250); P["B"] = (P["C"][0], 250 - 240 * .8); o = []
    for a, b, t, dx, dy in (("A", "C", "3 km", 0, 24), ("C", "B", "4 km", 30, 5), ("A", "B", "5 km", -26, -4)):
        p, q = P[a], P[b]; o.append(f.lien(p, q, INK2, 1.8) + f.halo((p[0] + q[0]) / 2 + dx, (p[1] + q[1]) / 2 + dy, t, 16, g=700, c=BLEU))
    for n, (dx, dy) in {"A": (-20, 6), "B": (0, -14), "C": (20, 20)}.items(): o.append(f.point(P[n], ORA, 8) + T(P[n][0] + dx, P[n][1] + dy, n, 20, INK, "middle", 700))
    X, Y = 380, 78
    for m, (t, M) in enumerate((("α = 1", [["0", "3/8", "5/8"], ["4/9", "0", "5/9"], ["4/7", "3/7", "0"]]), ("α = 2", [["0", "9/34", "25/34"], ["16/41", "0", "25/41"], ["16/25", "9/25", "0"]]))):
        x = X + m * 250; o.append(T(x, Y - 32, "W, " + t, 17, g=700))
        for i in range(3):
            o.append(T(x - 10, Y + i * 56 + 34, "ABC"[i], 15, INK2, "end") + T(x + i * 64 + 32, Y - 8, "ABC"[i], 15, INK2, "middle"))
            for j in range(3):
                a = M[i][j]; v = 0 if a == "0" else int(a.split("/")[0]) / int(a.split("/")[1]); c = FOND if v == 0 else SEQ[min(4, int(v * 5.4))]
                o.append(f'<rect x="{x+j*64}" y="{Y+i*56}" width="64" height="56" fill="{c}" stroke="{FIL}"/>' + T(x + j * 64 + 32, Y + i * 56 + 34, a, 16, FOND if v > .55 else INK, "middle", 700))
    ecrire("eco2-triangle", 850, 290, o, "Trois villes et leurs matrices de poids selon la puissance")
def seuils():
    x0, y0, x1, y1 = CARTE["boite"]; k = 300 / (y1 - y0); o = []
    for m, s in enumerate((100, 300, 722)):
        X = 14 + m * 330; tr = lambda p: (X + (p[0] - x0) * k, 74 + (p[1] - y0) * k)
        L = [(i, j) for i in range(48) for j in range(i) if D[i][j] <= s]; v = [sum(i in l for l in L) for i in range(48)]
        o.append(T(X, 26, f"{s} km : {len(L)} liens", 18, g=700) + T(X, 48, f"{v.count(0)} isolées" if v.count(0) else "aucune isolée", 15, ORA if v.count(0) else INK2))
        o.append(f'<g transform="translate({X-x0*k:.1f} {74-y0*k:.1f}) scale({k:.4f})"><path d="{CARTE["pays"]}" fill="{SEQ[0]}" stroke="#5F7770" stroke-width="2"/></g>')
        o.append(f'<path d="{"".join("M%.1f %.1fL%.1f %.1f" % (*tr(XY[a]), *tr(XY[b])) for a, b in L)}" stroke="#1F6B46" stroke-width="{[1.3,.6,.35][m]}" stroke-opacity="{[.9,.6,.5][m]}" fill="none"/>')
        for i in range(48): p = tr(XY[i]); o.append(f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="{4.6 if v[i]==0 else 2.5}" fill="{ORA if v[i]==0 else INK}"/>')
    ecrire("eco2-seuils", 1000, 395, o, "Liens entre chefs-lieux selon le seuil de distance")
def courbes():
    X = lambda d: 70 + (d - 50) * 1.5; Y = lambda v: 290 - v * 250; o = [T(20, 24, "Poids relatif d'un voisin, selon sa distance", 17, g=700)]
    for v in (0, .25, .5, .75, 1): o.append(f'<path d="M70 {Y(v)}H520" stroke="{FIL}"/>' + T(62, Y(v) + 5, f"{v:g}".replace(".", ","), 13, INK2, "end"))
    for d in (50, 100, 200, 300, 350): o.append(T(X(d), 312, f"{d} km", 13, INK2, "middle"))
    for a, c in ((.5, "#8FC08E"), (1, "#4C9560"), (2, "#17492F"), (4, ORA)):
        o.append(f'<path d="M{"L".join(f"{X(d):.1f} {Y((50/d)**a):.1f}" for d in range(50, 351, 3))}" fill="none" stroke="{c}" stroke-width="3"/>' + T(528, Y((50 / 350) ** a) + (5 if a != 4 else 9) - (9 if a == 2 else 0), f"α = {a:g}".replace(".", ","), 15, INK, g=700))
    ecrire("eco2-puissance", 610, 325, o, "Décroissance du poids avec la distance pour quatre puissances")
if __name__ == "__main__":
    triangle(); seuils(); courbes()
    (R / "js/eco2-03.json").write_text(json.dumps([{"n": w["n"], "q": Q[i], "x": round(XY[i][0], 1), "y": round(XY[i][1], 1)} for i, w in enumerate(CARTE["wilayas"])], ensure_ascii=False, separators=(",", ":")), encoding="utf8")
    assert [w["c"] for w in CARTE["wilayas"]] == [p["code"] for p in PTS]
