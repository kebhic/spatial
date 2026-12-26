"""Figures du chapitre 7.   python volumes/ECO2/figures/07.py      Aucun module à installer."""
import importlib.util
from pathlib import Path
ICI = Path(__file__).resolve().parent
s = importlib.util.spec_from_file_location("f03", ICI / "03.py"); f = importlib.util.module_from_spec(s); s.loader.exec_module(f)
from figures import T, INK, INK2, FIL, FOND, ORA, SEQ, ecrire
COUL = ["#1F6B46", "#2F6FA8", "#8A4F9E", "#B58A12", ORA, "#5B6770"]
def six():
    P = {"A": (50, 90), "B": (150, 130), "C": (60, 200), "D": (250, 90), "E": (320, 180), "F": (200, 235)}; G = [0, 0, 0, 1, 1, 4]; o = [T(20, 26, "Trois morceaux", 17, g=700)]
    for a, b in ("AB", "BC", "DE"): o.append(f.f.lien(P[a], P[b], COUL[G["ABCDEF".index(a)]], 4))
    for i, (n, (x, y)) in enumerate(P.items()): o.append(f'<circle cx="{x}" cy="{y}" r="16" fill="{COUL[G[i]]}"/>' + T(x, y + 6, n, 16, "#FFFFFF", "middle", 700))
    X, Y, s = 440, 62, 38; W = [["0", "1", "0", "0", "0", "0"], ["1/2", "0", "1/2", "0", "0", "0"], ["0", "1", "0", "0", "0", "0"], ["0", "0", "0", "0", "1", "0"], ["0", "0", "0", "1", "0", "0"], ["0"] * 6]
    o.append(T(X, 26, "La matrice W, par blocs", 17, g=700))
    for i in range(6):
        o.append(T(X - 10, Y + i * s + 25, "ABCDEF"[i], 15, INK2, "end") + T(X + i * s + 19, Y - 8, "ABCDEF"[i], 15, INK2, "middle"))
        for j in range(6): o.append(f'<rect x="{X+j*s}" y="{Y+i*s}" width="{s}" height="{s}" fill="{SEQ[2] if W[i][j] != "0" else FOND}" stroke="{FIL}"/>' + T(X + j * s + 19, Y + i * s + 25, W[i][j], 14, INK, "middle", 700 if W[i][j] != "0" else 400))
    for a, m, c in ((0, 3, 0), (3, 2, 1), (5, 1, 4)): o.append(f'<rect x="{X+a*s}" y="{Y+a*s}" width="{m*s}" height="{m*s}" fill="none" stroke="{COUL[c]}" stroke-width="3.5"/>')
    ecrire("eco2-morceaux", 700, 306, o, "Six villes en trois morceaux et leur matrice par blocs")
def reach(B):
    n = len(B); M = [[i == j or B[i][j] for j in range(n)] for i in range(n)]
    for k in range(n):
        for i in range(n):
            if M[i][k]: M[i] = [a or b for a, b in zip(M[i], M[k])]
    return M
def classes(B):
    M = reach(B); g = {}
    for i in range(48): g.setdefault(tuple(j for j in range(48) if M[i][j] and M[j][i]), 0)
    g = sorted(g, key=len, reverse=True); return [next(k for k, c in enumerate(g) if i in c) for i in range(48)], g
def cartes():
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 400 / (y1 - y0); o = []; V = [sorted((j for j in range(48) if j != i), key=lambda j: f.D[i][j]) for i in range(48)]
    S = [[i != j and f.D[i][j] <= 100 for j in range(48)] for i in range(48)]; K = [[j in V[i][:4] for j in range(48)] for i in range(48)]
    for m, (t, u, B) in enumerate((("Seuil de 100 km", "12 wilayas isolées", S), ("4 plus proches", "6 groupes forts", K))):
        X = 16 + m * 480; tr = lambda p: (X + (p[0] - x0) * k, 84 + (p[1] - y0) * k); c, g = classes(B)
        o.append(T(X, 26, t, 18, g=700) + T(X, 48, u, 15, INK2) + f'<g transform="translate({X-x0*k:.1f} {84-y0*k:.1f}) scale({k:.4f})"><path d="{f.CARTE["pays"]}" fill="{SEQ[0]}" stroke="#5F7770" stroke-width="2"/></g>')
        for i in range(48):
            for j in range(48):
                if B[i][j]: a, b = tr(f.XY[i]), tr(f.XY[j]); mm = c[i] == c[j]; o.append(f'<path d="M{a[0]:.1f} {a[1]:.1f}L{b[0]:.1f} {b[1]:.1f}" stroke="{COUL[min(c[i], 5)] if mm else "#8A979C"}" stroke-width="{1.8 if mm else 1}"' + ('' if mm else ' stroke-dasharray="5 4"') + '/>')
        for i in range(48): p = tr(f.XY[i]); seul = len(g[c[i]]) == 1; o.append(f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="{5 if seul else 3.8}" fill="{FOND if seul else COUL[c[i]]}" stroke="{ORA if seul else COUL[c[i]]}" stroke-width="2.2"/>')
    o.append(T(16, 512, "Même couleur : aller et retour possibles. Cercle vide : wilaya seule dans son groupe. Pointillé : sens unique.", 14, INK2))
    ecrire("eco2-groupes", 960, 526, o, "Wilayas isolées pour un seuil de 100 km et groupes forts des quatre plus proches voisins")
if __name__ == "__main__": six(); cartes()
