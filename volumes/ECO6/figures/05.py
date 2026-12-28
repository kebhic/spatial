"""Figures du chapitre 5 d'ECO6 et données de son atelier.   python volumes/ECO6/figures/05.py      Demande numpy, une minute."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g04", ICI / "04.py"); q4 = importlib.util.module_from_spec(s); s.loader.exec_module(q4)
R, T, INK, INK2, FIL, FOND, ecrire, fr, carte = q4.R, q4.T, q4.INK, q4.INK2, q4.FIL, q4.FOND, q4.ecrire, q4.fr, q4.carte
def bornes(g):
    o = []; n = g["nom"]; q = g["RG"]["selon les emplois"]["q"]; B, leg = (.1, .3, .6, 1), ("< 0,1", "0,1-0,3", "0,3-0,6", "0,6-1", "> 1"); L = (("El Bayadh", "El Bayadh", 104, 108, "end"), ("Alger", "Alger", 218, 50, "start"), ("Illizi", "Illizi", 338, 210, "start"))
    carte(o, 14, "La borne basse, en %", q[0], B, L, leg, n); carte(o, 474, "La borne haute, en %", q[2], B, L, leg, n); ecrire("eco6-bornes", 900, 460, o, "Effet sur l'emploi du pays, borne basse et borne haute")
def ombre(g):
    o = [T(14, 26, "Une main qui tremble, une ombre qui tremble plus", 16, g=700)]; X = lambda r: 60 + r / .92 * 360; Y = lambda t: 330 - t / 32 * 270
    for z in (0, 10, 20, 30): o.append(f'<path d="M60 {Y(z):.0f}H420" stroke="{FIL}"/>' + T(52, Y(z) + 5, str(z), 14, INK2, "end"))
    for r in (0, .2, .4, .6, .8): o.append(T(X(r), 352, fr(r, 1) if r else "0", 14, INK2, "middle"))
    for r, c in ((.5, "#5FA3AE"), (.8, "#C9500F")):
        a, b = 3 / (1 - r + .1), 3 / (1 - r - .1); o.append(f'<path d="M{X(r-.1):.1f} {Y(0):.0f}V{Y(a):.1f}H60V{Y(b):.1f}H{X(r+.1):.1f}V{Y(0):.0f}Z" fill="{c}" fill-opacity=".2"/><rect x="{X(r-.1):.1f}" y="{Y(0)-6:.0f}" width="{X(r+.1)-X(r-.1):.1f}" height="6" fill="{c}"/><rect x="60" y="{Y(b):.1f}" width="6" height="{Y(a)-Y(b):.1f}" fill="{c}"/>')
    u = np.linspace(0, .905, 120); o.append('<path d="M' + "L".join(f"{X(r):.1f} {Y(3/(1-r)):.1f}" for r in u) + f'" fill="none" stroke="{INK}" stroke-width="3"/>'); o += [T(74, Y(20), "de 10 à 30", 15, "#A03F0A", g=700), T(74, Y(6) + 5, "de 5 à 7,5", 15, "#25717F", g=700), T(240, 376, "force ρ, à 0,1 près", 14.5, INK2, "middle"), T(60, 50, "effet total 3/(1 − ρ)", 14.5, INK2)]
    o.append(T(490, 26, "Indirect : l'intervalle dit-il vrai ?", 16, g=700)); r_ = list(g["COUV"]); X = lambda r: 530 + r / .8 * 230; Y = lambda t: 330 - (t - 70) / 30 * 270
    for z in (70, 80, 90, 100): o.append(f'<path d="M530 {Y(z):.0f}H760" stroke="{FIL}"/>' + T(522, Y(z) + 5, f"{z}", 14, INK2, "end"))
    o.append(f'<path d="M530 {Y(95):.0f}H760" stroke="{INK}" stroke-dasharray="6 4" stroke-width="1.6"/>' + T(768, Y(95) + 1, "promis : 95 %", 14, INK))
    for k, (c, n, dy) in enumerate((("#C9500F", "la droite", 5), ("#5FA3AE", "les tirages", 4), ("#0A3F4A", "le recul", 22))): v = [g["COUV"][r]["indirect"][k] for r in r_]; o.append('<path d="M' + "L".join(f"{X(r):.1f} {Y(z):.1f}" for r, z in zip(r_, v)) + f'" fill="none" stroke="{c}" stroke-width="3"/>' + "".join(f'<circle cx="{X(r):.1f}" cy="{Y(z):.1f}" r="5" fill="{c}" stroke="{FOND}"/>' for r, z in zip(r_, v)) + T(768, Y(v[-1]) + dy, n, 15, c if k != 1 else "#25717F", g=700))
    for r in r_: o.append(T(X(r), 352, fr(r, 1) if r else "0", 14, INK2, "middle"))
    o += [T(645, 376, "vraie force ρ", 14.5, INK2, "middle"), T(530, 50, "intervalles justes, en %", 14.5, INK2)]; ecrire("eco6-ombre", 890, 390, o, "L'ombre qui tremble, et la part d'intervalles justes")
def donnees(g):
    o = {}
    for (q, m), M in g["MOD"].items():
        P = []; t = g["TAB"][q, m, "total"]
        for c in (t["recul"][1], t["c"], t["recul"][0]):                      # un point en moins : le signe change, les bornes aussi
            a = g["pentes"](g["GR"], m, 2, "total"); v = np.einsum("ij,jk,ik->i", a, M.A, a); B = M.B0[:, 0] - g["GR"][:, None] * M.B1[:, 0]; f = (a * B).sum(1) - c; L = g["LD"] - 24 * np.log(M.S[:, 0] + f * f / v); k = L.argmax(); b = B[k] - M.A @ a[k] * f[k] / v[k]; r = float(g["GR"][k])
            if c == t["c"]: r, b = float(M.r[0]), M.b[:, 0]
            P.append([round(r, 4), round(float(b[2]), 5), round(float(b[4]), 5) if m == "SDM" else 0]); assert abs((P[-1][1] + P[-1][2]) / (1 - P[-1][0]) - c) < 2e-3
        o[f"{q} {m}"] = dict(p=P, e={e: [[round(-10 * z, 2) for z in g["TAB"][q, m, e][k][::-1]] for k in ("droite", "tirages", "recul")] + [round(-10 * g["TAB"][q, m, e]["c"], 2)] for e in ("indirect", "total")})
    Path("js/eco6-05.json").write_text(json.dumps(o, ensure_ascii=False), encoding="utf8")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/05.py"))
    bornes(g); ombre(g); donnees(g)
