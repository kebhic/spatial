"""Figures du chapitre 6 d'ECO7.   python volumes/ECO7/figures/06.py      Demande numpy."""
import contextlib, importlib.util, io, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g03", ICI / "03.py"); q3 = importlib.util.module_from_spec(s); s.loader.exec_module(q3)
R, T, INK, INK2, FIL, FOND, ecrire, fr, fond, cadre, ligne, D5 = q3.R, q3.T, q3.INK, q3.INK2, q3.FIL, q3.FOND, q3.ecrire, q3.fr, q3.fond, q3.cadre, q3.ligne, q3.D5; OR, BL = "#C9500F", "#25717F"
def points(o, X, Y, P, v, c, k, dy): o.append(ligne(X, Y, P, v, c) + "".join(f'<circle cx="{X(i):.1f}" cy="{Y(z):.1f}" r="5.5" fill="{c}" stroke="{FOND}"/>' + T(X(i), Y(z) + dy, fr(z, k), 14.5, c, "middle", 700) for i, z in zip(P, v)))
def elan(g):
    o = []; Ts = (2, 5, 11, 19, 40); P = range(5); C = g["CR"]; X, Y = cadre(o, 60, 310, (-.3, 4.3), (-.2, 1), (), (0, .25, .5, .75, 1), "Élan trouvé", "nombre d'années", "τ", 2); o += [T(X(i), 312, str(a), 14, INK2, "middle") for i, a in zip(P, Ts)] + [f'<path d="M60 {Y(.9):.1f}h310" stroke="{INK}" stroke-width="2" stroke-dasharray="7 5"/>' + T(66, Y(.9) + 20, "vrai : 0,90", 14.5, INK, g=700)]; points(o, X, Y, P, [C[a][0] for a in Ts], BL, 2, 24)
    X, Y = cadre(o, 500, 310, (-.3, 4.3), (0, 50), (), (0, 5, 20, 35, 50), "Fausses étoiles sur l'écho", "nombre d'années", "en %", 0); o += [T(X(i), 312, str(a), 14, INK2, "middle") for i, a in zip(P, Ts)]; points(o, X, Y, P, [100 * C[a][3] for a in Ts], OR, 0, -12); points(o, X, Y, P, [100 * C[a][2] for a in Ts], BL, 0, 20)
    o.append(f'<path d="M500 366h26" stroke="{OR}" stroke-width="3"/>' + T(534, 371, "statique", 14.5, INK2) + f'<path d="M620 366h26" stroke="{BL}" stroke-width="3"/>' + T(654, 371, "dynamique", 14.5, INK2)); ecrire("eco7-elan", 850, 384, o, "L'élan trouvé et les fausses étoiles, selon le nombre d'années")
def legende(o, x, y, B, l=80): N = ("< −" + B[1], f"−{B[1]} à −{B[0]}", "presque 0", f"{B[0]} à {B[1]}", "> " + B[1]); o += [f'<rect x="{x+i*(l+4)}" y="{y}" width="{l}" height="14" fill="{D5[i]}" stroke="#5F7770"/>' + T(x + i * (l + 4) + l / 2, y + 32, n, 14, INK2, "middle") for i, n in enumerate(N)]
def chocs(g):
    o = []; m = g["moran"]; S, Dy = g["ST"]["u"], g["DY"]["u"]
    for i, (t, z) in enumerate((("Statique : la vitesse", S[-1]), ("Dynamique : le coup de pédale", Dy[-1]))): X = 14 + i * 300; o.append(T(X, 26, t, 17, g=700)); fond(o, X, 46, 265, [D5[sum(q >= b for b in (-.1, -.03, .03, .1))] for q in z])
    legende(o, 14, 328, ("0,03", "0,1"), 98); X, Y = cadre(o, 676, 262, (2004, 2022), (-.25, .35), (2004, 2010, 2016, 2022), (-.2, 0, .2), "Indice de Moran du reste", "", "", 1)
    a = range(2004, 2023); o += [ligne(X, Y, a, [m(z) for z in S], OR), ligne(X, Y, a, [m(z) for z in Dy], BL), T(X(2009), Y(.24), "statique", 15, OR, g=700), T(X(2008.4), Y(-.15), "dynamique", 15, BL, g=700)]; ecrire("eco7-chocs", 964, 372, o, "Ce que chaque modèle n'explique pas, en 2022, et sa ressemblance entre voisines")
def but(g):
    o = []; B = (-.4, -.1, .1, .4)
    for i, (t, z) in enumerate((("Niveau en 2022", g["ACT"]), ("Reste à faire, élan 0,90", g["G"]["direct"][1]), ("Reste à faire, élan 0,95", g["G"]["corrigé"][1]))): X = 14 + i * 315; o.append(T(X, 26, t, 18, g=700)); fond(o, X, 46, 280, [D5[sum(q >= b for b in B)] for q in z])
    legende(o, 14, 344, ("0,1", "0,4"), 98); ecrire("eco7-but", 960, 388, o, "Le niveau de 2022 et le chemin qui reste, pour deux valeurs de l'élan")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/06.py"))
    elan(g); chocs(g); but(g)
