"""Figures du chapitre 4.   python volumes/ECO2/figures/04.py      Aucun module à installer."""
import importlib.util
from pathlib import Path
ICI = Path(__file__).resolve().parent
s = importlib.util.spec_from_file_location("f03", ICI / "03.py"); f = importlib.util.module_from_spec(s); s.loader.exec_module(f)
from figures import T, INK, INK2, FIL, FOND, ORA, SEQ, ecrire
def voisins(k): return [sorted((j for j in range(48) if j != i), key=lambda j: f.D[i][j])[:k] for i in range(48)]
def route():
    x = [0, 2, 5, 9, 20]; X = lambda v: 40 + v * 24; Y = 128; o = [T(20, 26, "Qui choisit qui, avec k = 2", 17, g=700)]
    o.append(f'<path d="M{X(0)} {Y}H{X(20)}" stroke="{FIL}" stroke-width="5"/><defs><marker id="p" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto"><path d="M0 0.6L8 4L0 7.4Z" fill="context-stroke"/></marker></defs>')
    K = [sorted((j for j in range(5) if j != i), key=lambda j: abs(x[i] - x[j]))[:2] for i in range(5)]
    for i, v in enumerate(K):
        for j in v:
            m = i in K[j]; s = 1 if j > i else -1; h = 14 + abs(x[i] - x[j]) * 5.2; a, b = X(x[i]), X(x[j]); c = "#1F6B46" if m else ORA; d = 9
            y0 = Y - s * d; o.append(f'<path d="M{a+s*4:.0f} {y0:.0f}Q{(a+b)/2:.0f} {Y-s*(h*1.55+d):.0f} {b-s*4:.0f} {y0:.0f}" fill="none" stroke="{c}" stroke-width="2.2"/>')
            t = 5.5; o.append(f'<path d="M{b-s*4:.1f} {y0:.1f}l{-s*9:.1f} {-s*1.5:.1f}l{s*5:.1f} {-s*8:.1f}Z" fill="{c}"/>')
    for n, v in zip("ABCDE", x): o.append(f'<circle cx="{X(v)}" cy="{Y}" r="8" fill="{INK}"/>' + T(X(v), Y + 5, n, 13, FOND, "middle", 700))
    for n, v in zip("ABCDE", x): pass
    o[1] = o[1].split("<defs>")[0]
    o.append(T(40, 238, "en vert, choix réciproques ; en orange, choix sans retour", 14, INK2) + T(40, 258, "arcs du haut : vers la droite ; arcs du bas : vers la gauche", 14, INK2))
    X0, Y0, s = 640, 66, 40; o.append(T(X0, 26, "La matrice K", 17, g=700))
    for i in range(5):
        o.append(T(X0 - 10, Y0 + i * s + 26, "ABCDE"[i], 15, INK2, "end") + T(X0 + i * s + 20, Y0 - 8, "ABCDE"[i], 15, INK2, "middle") + T(X0 + i * s + 20, Y0 + 5 * s + 24, str(sum(i in v for v in K)), 16, ORA, "middle", 700))
        for j in range(5):
            u = j in K[i]; o.append(f'<rect x="{X0+j*s}" y="{Y0+i*s}" width="{s}" height="{s}" fill="{SEQ[2] if u else FOND}" stroke="{FIL}"/>' + T(X0 + j * s + 20, Y0 + i * s + 26, str(int(u)), 15, INK, "middle", 700 if u else 400))
    o.append(T(X0 - 10, Y0 + 5 * s + 24, "choisie", 14, ORA, "end")); ecrire("eco2-route", 870, 305, o, "Cinq communes sur une route, leurs deux plus proches voisines et la matrice K")
def cartes():
    x0, y0, x1, y1 = f.CARTE["boite"]; k0 = 400 / (y1 - y0); o = []
    for m, k in enumerate((1, 4)):
        X = 16 + m * 480; tr = lambda p: (X + (p[0] - x0) * k0, 84 + (p[1] - y0) * k0); V = voisins(k); r = [sum(i in v for v in V) for i in range(48)]
        o.append(T(X, 26, f"k = {k} : " + ("15 groupes séparés" if k == 1 else "un seul groupe"), 18, g=700) + T(X, 48, f"{r.count(0)} wilayas jamais choisies" if r.count(0) > 1 else "une wilaya jamais choisie", 15, ORA))
        o.append(f'<g transform="translate({X-x0*k0:.1f} {84-y0*k0:.1f}) scale({k0:.4f})"><path d="{f.CARTE["pays"]}" fill="{SEQ[0]}" stroke="#5F7770" stroke-width="2"/></g>')
        for i, v in enumerate(V):
            for j in v: a, b = tr(f.XY[i]), tr(f.XY[j]); o.append(f'<path d="M{a[0]:.1f} {a[1]:.1f}L{b[0]:.1f} {b[1]:.1f}" stroke="{"#1F6B46" if i in V[j] else ORA}" stroke-width="{2 if k == 1 else 1.1}"/>')
        for i in range(48): p = tr(f.XY[i]); o.append(f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="{3.4 if r[i] else 5}" fill="{INK if r[i] else FOND}" stroke="{INK if r[i] else ORA}" stroke-width="{0 if r[i] else 2.4}"/>')
    o.append(T(16, 512, "En vert, choix réciproques ; en orange, choix sans retour ; cercle vide, wilaya que personne ne choisit.", 14, INK2))
    ecrire("eco2-knn", 960, 526, o, "Les plus proches voisins des 48 chefs-lieux pour k = 1 et k = 4")
if __name__ == "__main__": route(); cartes()
