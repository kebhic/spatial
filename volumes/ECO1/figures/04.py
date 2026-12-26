"""Figures du chapitre 4 d'ECO1.   python volumes/ECO1/figures/04.py      Demande numpy."""
import contextlib, importlib.util, io, os, runpy
from pathlib import Path
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI / "01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
VERT, BLEU = "#1F6B46", "#2F6FA8"; L = lambda P: "M" + "L".join(f"{x:.1f} {y:.1f}" for x, y in P)
def reactions(tours):
    X = lambda v: 70 + (v - 6) * 58; Y = lambda v: 400 - (v - 6) * 45; o = []
    for v in range(6, 15, 2): o += [f'<path d="M{X(v)} {Y(14)}V400M70 {Y(v)}H{X(14)}" stroke="{FIL}" stroke-width=".8"/>', T(X(v), 420, str(v), 15, INK2, "middle"), T(60, Y(v) + 5, str(v), 15, INK2, "end")]
    d = lambda P, c, w=3, x="": f'<path d="{L([(X(p), Y(q)) for p, q in P])}" stroke="{c}" stroke-width="{w}" fill="none" {x}/>'
    o += [d([(6, 9), (14, 13)], BLEU), d([(6.5, 7), (10, 14)], ORA, 2.2, 'stroke-dasharray="7 5"'), d([(9.5, 7), (13, 14)], ORA)]
    P = [(8, 10), (11, 10)]; xa = 11
    for p, q in tours[:3]: P += [(p, P[-1][1])] if p != P[-1][0] else []; P += [(p, q)]
    o.append(d(P + [(12, 12)], INK, 2))
    for p, q, t, dx, dy, an in ((8, 10, "départ : 8 et 10", -12, -10, "end"), (12, 12, "arrivée : 12 et 12", 14, 22, "start")): o.append(f'<circle cx="{X(p)}" cy="{Y(q)}" r="7" fill="{INK}"/>' + T(X(p) + dx, Y(q) + dy, t, 16, INK, an, 700))
    o += [T(X(14) + 14, Y(13) + 5, "B réagit à A", 16, BLEU, g=700), T(X(13) + 8, Y(14) + 6, "A réagit à B, après le choc", 16, ORA, g=700), T(X(10) - 10, Y(14) + 6, "avant", 16, ORA, "end", 700), T(X(10), 444, "taux de A, en %", 15, INK2, "middle"), T(70, 26, "taux de B, en %", 15, INK2)]
    ecrire("eco1-reactions", 790, 458, o, "Deux communes qui réagissent l'une à l'autre, avant et après un choc en A")
def criteres(g):
    r, m, l = g["R"], g["m"], g["L"]; i = (r >= -.2) & (r <= .961); r, m, l = r[i][::60], m[i][::60], l[i][::60]; X = lambda v: 60 + (v + .2) * 520; o = []
    Y = lambda v, M: 60 + (M - v) * 24
    for v in (-.2, 0, .2, .4, .6, .8): o.append(f'<path d="M{X(v):.0f} 50V318" stroke="{FIL}" stroke-width=".8"/>' + T(X(v), 340, fr(v), 15, INK2, "middle"))
    for c, q, M, x, t in ((ORA, m, g["m"].max(), g["EST"]["moindres carrés"][0], "moindres carrés"), (VERT, l, g["L"].max(), g["EST"]["vraisemblance"][0], "vraisemblance")):
        P = [(X(p), Y(z, M)) for p, z in zip(r, q) if Y(z, M) < 318]; o.append(f'<path d="{L(P)}" stroke="{c}" stroke-width="3.2" fill="none"/><path d="M{X(x):.1f} 60V318" stroke="{c}" stroke-width="1.8" stroke-dasharray="6 5"/><circle cx="{X(x):.1f}" cy="60" r="6.5" fill="{c}"/>' + T(X(x), 24, t, 16, c, "middle", 700) + T(X(x), 44, fr(x, 2), 16, c, "middle", 700))
    o += [T(X(.38), 364, "intensité supposée", 15, INK2, "middle"), f'<path d="M60 318H{X(.96):.0f}" stroke="{INK2}" stroke-width="1.2"/>']
    ecrire("eco1-criteres", 740, 378, o, "Deux critères pour l'intensité : les moindres carrés culminent à 0,76, la vraisemblance à 0,49")
def tailles(S):
    X = {49: 150, 196: 320, 784: 490}; Y = lambda v: 300 - (v - .4) * 750; o = []
    for v in (.4, .5, .6, .7): o.append(f'<path d="M70 {Y(v)}H560" stroke="{INK if v == .5 else FIL}" stroke-width="{2 if v == .5 else .8}" {"stroke-dasharray=" + chr(34) + "7 5" + chr(34) if v == .5 else ""}/>' + T(60, Y(v) + 5, fr(v), 15, INK2, "end"))
    for n, x in X.items(): o.append(T(x, 326, str(n), 15, INK2, "middle"))
    for k, c, t, dy in ((0, ORA, "moindres carrés", 5), (1, BLEU, "deux étapes", -10), (2, VERT, "vraisemblance", 22)): P = [(X[n], Y(S[n][k])) for n in X]; o.append(f'<path d="{L(P)}" stroke="{c}" stroke-width="3" fill="none"/>' + "".join(f'<circle cx="{x}" cy="{y:.1f}" r="6" fill="{c}"/>' for x, y in P) + T(505, P[-1][1] + dy, t, 16, c, g=700))
    o += [T(70, 40, "intensité estimée (médiane)", 15, INK2), T(320, 350, "nombre de territoires", 15, INK2, "middle"), T(78, Y(.5) + 20, "vraie valeur", 15, INK, g=700)]
    ecrire("eco1-tailles", 660, 366, o, "Avec plus de territoires, les moindres carrés restent loin de la vraie valeur")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/04.py"))
    reactions(g["TOURS"]); criteres(g); tailles(g["TAILLE"])
