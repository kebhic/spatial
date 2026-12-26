"""Figures du chapitre 6.   python volumes/ECO2/figures/06.py      Aucun module à installer."""
import csv, importlib.util
from pathlib import Path
ICI = Path(__file__).resolve().parent
s = importlib.util.spec_from_file_location("f03", ICI / "03.py"); f = importlib.util.module_from_spec(s); s.loader.exec_module(f)
from figures import T, INK, INK2, FIL, FOND, ORA, SEQ, R, ecrire
def deux():
    P = {"A": (55, 90), "B": (55, 230), "C": (165, 160), "D": (270, 160)}; o = [T(20, 26, "Le réseau", 17, g=700)]
    for a, b in ("AB", "AC", "BC", "CD"): o.append(f.f.lien(P[a], P[b], "#1F6B46", 4))
    for n, (x, y) in P.items(): o.append(f'<circle cx="{x}" cy="{y}" r="16" fill="{INK}"/>' + T(x, y + 6, n, 16, FOND, "middle", 700))
    A = [[0, 1, 1, 0], [1, 0, 1, 0], [1, 1, 0, 1], [0, 0, 1, 0]]; Y, s = 78, 50
    for m, (t, g) in enumerate((("Par ligne", lambda i, j: A[i][j] / sum(A[i])), ("Par le rayon spectral", lambda i, j: A[i][j] / 2.17009))):
        X = 360 + m * 325; o.append(T(X, 26, t, 17, g=700) + T(X + 4 * s + 33, Y - 8, "total", 14, ORA, "middle"))
        for i in range(4):
            o.append(T(X - 10, Y + i * s + 31, "ABCD"[i], 15, INK2, "end") + T(X + i * s + 25, Y - 8, "ABCD"[i], 15, INK2, "middle") + T(X + 4 * s + 33, Y + i * s + 31, f"{sum(g(i, j) for j in range(4)):.2f}".replace(".", ","), 16, ORA, "middle", 700))
            for j in range(4):
                v = g(i, j); o.append(f'<rect x="{X+j*s}" y="{Y+i*s}" width="{s}" height="{s}" fill="{FOND if v == 0 else SEQ[min(4, int(v * 4.6))]}" stroke="{FIL}"/>' + T(X + j * s + 25, Y + i * s + 31, "0" if v == 0 else f"{v:.2f}".replace(".", ","), 15, FOND if v > .6 else INK, "middle", 700 if v else 400))
    ecrire("eco2-normaliser", 950, 296, o, "Quatre villes et leurs poids normalisés par ligne puis par le rayon spectral")
def total(B, tau, rho=.5):
    e = [1.] * 48
    for _ in range(120): e = [1 + rho * sum(b * x for b, x in zip(B[i], e)) / tau[i] for i in range(48)]
    return e
def chocs():
    c = [p["code"] for p in f.PTS]; C = [[0.] * 48 for _ in c]; D = [[0.] * 48 for _ in c]
    for n, M, k in (("contiguite_48", C, None), ("routes_48", D, "km_route")):
        for r in csv.DictReader((R / f"donnees/algerie/{n}.csv").open(encoding="utf8")): i, j = c.index(r["code_i"]), c.index(r["code_j"]); M[i][j] = M[j][i] = 1 / float(r[k]) if k else 1.
    def rayon(B):
        v = [1.] * 48
        for _ in range(3000): u = [x + sum(b * a for b, a in zip(l, v)) for l, x in zip(B, v)]; m = max(u); v = [x / m for x in u]
        return m - 1
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 300 / (y1 - y0); o = []; B = (1.4, 1.7, 2, 2.3); coul = ["#F3F0DC", *SEQ[1:]]
    for m, (t, u, M, tau) in enumerate((("Par ligne", "2,00 partout", C, [sum(l) for l in C]), ("Rayon, contiguïté", "de 1,32 à 2,56", C, [rayon(C)] * 48), ("Rayon, routes", "de 1,17 à 2,48", D, [rayon(D)] * 48))):
        e = total(M, tau); X = 14 + m * 330; o.append(T(X, 26, t, 18, g=700) + T(X, 48, u, 15, INK2) + f'<g transform="translate({X-x0*k:.1f} {66-y0*k:.1f}) scale({k:.4f})">')
        for w, v in zip(f.CARTE["wilayas"], e): o.append(f'<path d="{w["d"]}" fill="{coul[sum(v >= b - 1e-6 for b in B)]}" stroke="#5F7770" stroke-width="1.6"/>')
        o.append("</g>")
    for i, t in enumerate(("moins de 1,4", "1,4 à 1,7", "1,7 à 2", "2 à 2,3", "2,3 et plus")): o.append(f'<rect x="{14+i*150}" y="384" width="22" height="16" fill="{coul[i]}" stroke="#5F7770"/>' + T(42 + i * 150, 397, t, 14, INK2))
    ecrire("eco2-choc", 1000, 412, o, "Effet total d'un choc de 1 dans toutes les wilayas selon la normalisation")
if __name__ == "__main__": deux(); chocs()
