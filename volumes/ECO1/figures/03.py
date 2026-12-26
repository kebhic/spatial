"""Figures du chapitre 3 d'ECO1.   python volumes/ECO1/figures/03.py      Demande numpy."""
import contextlib, importlib.util, io, os, runpy
from pathlib import Path
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI / "01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
from figures import SEQ
def canaux():
    o = ['<defs>' + "".join(f'<marker id="{i}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0 0L10 5L0 10z" fill="{c}"/></marker>' for i, c in (("g", INK2), ("o", ORA))) + '</defs>']
    Y = {"x": 96, "y": 190, "u": 284}; F = lambda x0, y0, x1, y1, c, m, w, d="": f'<path d="M{x0} {y0}L{x1} {y1}" stroke="{c}" stroke-width="{w}" marker-end="url(#{m})" {d} fill="none"/>'
    for q, (t, s) in enumerate((("Canal y", "le résultat du voisin"), ("Canal X", "les caractéristiques du voisin"), ("Canal erreurs", "ce que l'on n'observe pas"))):
        U = 20 + q * 316; A, B = U + 62, U + 212; o.append(T(U, 28, t, 19, g=700) + T(U, 50, s, 15, INK2))
        for X in (A, B): o += [F(X, Y["x"] + 23, X, Y["y"] - 25, INK2, "g", 2), F(X, Y["u"] - 23, X, Y["y"] + 25, INK2, "g", 2)]
        if q == 0: o.append(F(A + 27, 190, B - 27, 190, ORA, "o", 3.6, 'marker-start="url(#o)"'))
        if q == 1: o += [F(A + 20, 113, B - 21, 173, ORA, "o", 3.6), F(B - 20, 113, A + 21, 173, ORA, "o", 3.6)]
        if q == 2: o.append(F(A + 27, 284, B - 27, 284, ORA, "o", 3.6, 'marker-start="url(#o)"'))
        for X, l in ((A, "A"), (B, "B")):
            for v, h in Y.items(): o.append(f'<circle cx="{X}" cy="{h}" r="23" fill="{FOND}" stroke="{INK}" stroke-width="1.8" {"stroke-dasharray=" + chr(34) + "5 4" + chr(34) if v == "u" else ""}/>' + T(X, h + 6, v, 19, INK, "middle", 700))
            o.append(T(X, 334, "ville " + l, 15, INK2, "middle"))
    ecrire("eco1-canaux", 960, 350, o, "Les trois canaux d'interaction entre deux villes")
def chocs(C):
    o = []
    for q, (c, t) in enumerate((("y", "Canal y"), ("X", "Canal X"), ("erreurs", "Canal erreurs"))):
        for l, (v, s) in enumerate(zip(C[c], ("x augmente de 1 en A", "choc imprévu de 6 en A"))):
            U, Z = 24 + q * 305, 205 + l * 215
            if l == 0: o.append(T(U, 30, t, 19, g=700))
            o.append(T(U, Z - 143, s, 15, INK2) + f'<path d="M{U} {Z}H{U+240}" stroke="{FIL}" stroke-width="2"/>')
            for i, e in enumerate(v): X = U + 18 + i * 76; h = 14.5 * e; o.append((f'<rect x="{X}" y="{Z-h:.1f}" width="52" height="{h:.1f}" fill="{ORA if i == 0 else SEQ[3]}"/>' if e > .01 else "") + T(X + 26, Z - h - 8, fr(e, 0), 16, INK, "middle", 700) + T(X + 26, Z + 20, "ABC"[i], 15, INK, "middle"))
    ecrire("eco1-chocs", 920, 452, o, "Deux chocs, trois canaux : ce qui arrive aux villes A, B et C")
def djelfa(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 300 / (y1 - y0); o = []; W = f.CARTE["wilayas"]
    for q, (c, t) in enumerate((("y", "Canal y"), ("X", "Canal X"), ("erreurs", "Canal erreurs"))):
        U = 14 + q * 325; e = -g["EFF"][c]; v = e[g["vois"]].mean(); o.append(T(U, 26, t, 18, g=700) + T(U, 48, f"voisines : {fr(-v, 2)} en moyenne" if v > 0 else "voisines : aucun effet", 15, INK2) + f'<g transform="translate({U-x0*k:.1f} {62-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(W, e): o.append(f'<path d="{w["d"]}" fill="{ORA if z > 1 else SEQ[0] if z < 1e-9 else SEQ[1 + (z >= .02) + (z >= .1)]}" stroke="#5F7770" stroke-width="1.5"/>')
        o.append("</g>")
    for x, c, t in ((14, SEQ[0], "aucun effet"), (150, SEQ[1], "moins de 0,02 point"), (340, SEQ[2], "0,02 à 0,1"), (470, SEQ[3], "0,1 et plus"), (610, ORA, "Djelfa, près de 2 points")): o.append(f'<rect x="{x}" y="380" width="22" height="16" fill="{c}" stroke="#5F7770"/>' + T(x + 28, 393, t, 14, INK2))
    ecrire("eco1-djelfa", 990, 410, o, "Dix points d'urbanisation en plus à Djelfa : baisse prévue de l'analphabétisme selon le canal")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/03.py"))
    canaux(); chocs(g["CHOC"]); djelfa(g)
