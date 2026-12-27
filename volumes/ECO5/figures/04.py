"""Figures du chapitre 4 d'ECO5 et données de son atelier.   python volumes/ECO5/figures/04.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
DIV = ["#0B6170", "#8FC3CC", "#F7F9F7", "#F3B08A", "#C9500F"]
VERT = "#1F6B46"
def trois(g):
    m, W, X, N = g["m"], g["W"], g["X"], 48; y = g["Y"]["industrie"]; l, LM, LR, WA = g["ETU"]["industrie"]["SEM"][:4]; e = m.M(y); s2 = e @ e / N; T_ = np.sum(W * W) + np.sum(W * W.T); d = e @ W @ e / s2; r = np.linspace(-.03, .95, 197); c = []
    for v in r: B = np.eye(N) - v * W; u = B @ y; Z = B @ X; u = u - Z @ np.linalg.lstsq(Z, u, rcond=None)[0]; c.append(np.linalg.slogdet(B)[1] - N / 2 * np.log(u @ u / N))
    c = np.array(c) - float(m.reg(y[:, None])[0]); h = LR / 2; Xx = lambda v: 210 + v * 560; Yy = lambda v: 210 - v * 44; o = []; P = lambda q: " ".join(f"{Xx(a):.1f},{Yy(b):.1f}" for a, b in zip(r, q) if b > -3.6)
    o += [f'<path d="M70 {Yy(0)}H760" stroke="{INK2}" stroke-width="1"/>', f'<path d="M70 {Yy(h):.1f}H{Xx(l):.1f}" stroke="{INK2}" stroke-width="1" stroke-dasharray="3 4"/>']
    o += [f'<polyline points="{P(d*r-T_*r*r/2)}" fill="none" stroke="{VERT}" stroke-width="3" stroke-dasharray="9 6"/>', f'<polyline points="{P(h-(r-l)**2/2*WA/l**2)}" fill="none" stroke="{ORA}" stroke-width="3" stroke-dasharray="9 6"/>', f'<polyline points="{P(c)}" fill="none" stroke="{INK}" stroke-width="4"/>']
    for x, a, b, k, t, z in ((172, 0, LM / 2, VERT, "LM/2", LM / 2), (128, 0, h, INK, "LR/2", h), (84, h - WA / 2, h, ORA, "Wald/2", WA / 2)): o += [f'<path d="M{x} {Yy(a):.1f}V{Yy(b):.1f}M{x-7} {Yy(a):.1f}h14M{x-7} {Yy(b):.1f}h14" stroke="{k}" stroke-width="3" fill="none"/>', T(x, Yy(a) + 20, t, 14, k, "middle", 700), T(x, Yy(a) + 38, fr(z, 2), 14, k, "middle")]
    o += [f'<circle cx="{Xx(0)}" cy="{Yy(0)}" r="6" fill="{INK}"/>', T(Xx(0) + 12, Yy(0) + 20, "le pied", 15, INK, g=700), f'<circle cx="{Xx(l):.1f}" cy="{Yy(h):.1f}" r="6" fill="{INK}"/>', T(Xx(l), Yy(h) - 14, "le sommet, λ = " + fr(l, 2), 15, INK, "middle", 700)] + [T(Xx(v), 392, fr(v, 1) if v else "0", 14, INK2, "middle") for v in (0, .2, .4, .6, .8)] + [T(Xx(.4), 416, "λ", 15, INK2, "middle")]
    ecrire("eco5-trois", 790, 428, o, "Une colline, la parabole du pied et la parabole du sommet")
def contrainte(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 340 / (y1 - y0); o = []; B = (-1, -.25, .25, 1)
    for j, (t, v, N) in enumerate((("Densité de PME, total 20,19", g["CON"]["PME"], (("Béjaïa", "Bejaia", 418, 118), ("Tindouf", "Tindouf", 108, 330))), ("Emploi industriel, total 10,83", g["CON"]["industrie"], (("Béjaïa", "Bejaia", 418, 118), ("Béchar", "Bechar", 100, 150))))):
        X, Yy = 14 + j * 440, 56; o.append(T(X, 26, t, 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{DIV[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
        for i, n in enumerate(("< −1", "", "", "", "> 1")): o.append(f'<rect x="{X+i*76}" y="418" width="72" height="14" fill="{DIV[i]}" stroke="#5F7770"/>' + T(X + i * 76 + 36, 450, n, 14, INK2, "middle"))
        P = {n: (X + (p[0] - x0) * k, 56 + (p[1] - y0) * k) for n, p in zip(g["nom"], f.XY)}
        for n, m, u, y in N: a, b = P[m]; u += j * 440; o.append(f'<path d="M{a:.0f} {b:.0f}L{u+4 if u < a else u-34} {y-5 if u < a else y-15}" stroke="{INK}" stroke-width="1.2"/><circle cx="{a:.0f}" cy="{b:.0f}" r="3" fill="{INK}"/>' + T(u, y, f'{n} {fr(v[g["nom"].index(m)], 1).replace("-", "−")}', 15, INK, "end", 700))
    ecrire("eco5-contrainte", 880, 460, o, "Part de chaque wilaya dans le rapport de vraisemblance du SEM face au SDM")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/04.py"))
    trois(g); contrainte(g)
