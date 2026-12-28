"""Figures du chapitre 6 d'ECO6.   python volumes/ECO6/figures/06.py      Demande numpy."""
import contextlib, importlib.util, io, os, runpy
from pathlib import Path
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g04", ICI / "04.py"); q4 = importlib.util.module_from_spec(s); s.loader.exec_module(q4)
R, T, INK, INK2, FIL, FOND, ecrire, carte = q4.R, q4.T, q4.INK, q4.INK2, q4.FIL, q4.FOND, q4.ecrire, q4.carte
def parfum(g):
    o = []; n = g["nom"]; j = n.index("Djelfa"); B, leg = (.05, .2, .6, 1.5), ("< 0,05", "0,05-0,2", "0,2-0,6", "0,6-1,5", "> 1,5"); L = (("Laghouat", "Laghouat", 104, 108, "end"), ("Djelfa", "Djelfa", 250, 50, "start"), ("Tamanrasset", "Tamanrasset", 344, 340, "start"))
    for X, m, t in ((14, "SLX", "Local : le SLX, en %"), (474, "SAR", "Global : le SAR, en %")): carte(o, X, t, abs(-10 * g["SS"][m][:, j]), B, L, leg, n)
    o = [q.replace("Tamanrasset 0,00", "Tamanrasset 0") for q in o]; ecrire("eco6-parfum", 950, 460, o, "Un point en moins à Djelfa, effet local et effet global")
def table(g):
    o = []; n = g["nom"]; carte(o, 14, "Combien de wilayas à la table ? (SAR)", g["TAB"]["SAR"].astype(float), (5, 8, 11, 14), (("Laghouat", "Laghouat", 104, 108, "end"), ("Djelfa", "Djelfa", 250, 50, "start"), ("Illizi", "Illizi", 338, 210, "start")), ("3-4", "5-7", "8-10", "11-13", "14-17"), n); o = [q.replace(",00<", "<") for q in o]
    o.append(T(490, 26, "Le bon modèle est-il reconnu ?", 17, g=700)); ks = (1, 2, 5, 10, 20); X = lambda i: 540 + i * 62; Y = lambda p: 380 - (p - 50) / 50 * 300
    for z in (50, 60, 70, 80, 90, 100): o.append(f'<path d="M530 {Y(z):.0f}H800" stroke="{INK if z == 50 else FIL}" {"stroke-dasharray=\'6 4\'" if z == 50 else ""}/>' + T(522, Y(z) + 5, f"{z}", 14, INK2, "end"))
    for a, c, t, dy in (("SAR", "#5FA3AE", "SAR ou SLX", -6), ("SDM", "#C9500F", "SDM ou SDEM", 5)):
        v = [sum(g["CHOIX"][a, k]) / 2 for k in ks]; o.append('<path d="M' + "L".join(f"{X(i)} {Y(p):.1f}" for i, p in enumerate(v)) + f'" fill="none" stroke="{c}" stroke-width="3"/>' + "".join(f'<circle cx="{X(i)}" cy="{Y(p):.1f}" r="5" fill="{c}" stroke="{FOND}"/>' for i, p in enumerate(v)) + T(806, Y(v[-1]) + dy, t, 15, "#25717F" if a == "SAR" else "#A03F0A", g=700))
    for i, k in enumerate(ks): o.append(T(X(i), 402, str(k), 14, INK2, "middle"))
    o += [T(664, 428, "copies de la carte", 14.5, INK2, "middle"), T(806, Y(50) + 5, "pile ou face", 14, INK2), T(530, 52, "essais justes, en %", 14.5, INK2)]; ecrire("eco6-table", 920, 460, o, "La table de réunion, et le choix entre local et global")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/06.py"))
    parfum(g); table(g)
