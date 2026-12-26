"""Figures du chapitre 8 d'ECO3 et données de son atelier.   python volumes/ECO3/figures/08.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, ORA, COUL, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.ORA, a.COUL, a.ecrire, a.fr
def collines(g):
    o = []; G = g["S"]["urbanisation"].G; k = 105; pas = (G[1] - G[0]) * k
    for q, (n, t) in enumerate((("aucune variable", "Aucune variable"), ("urbanisation", "Urbanisation"), ("urbanisation et analphabétisme", "Et analphabétisme"))):
        U = 62 + q * 282; X, Y = lambda v: U + (v + 1.4) * k, lambda v: 296 - (v + 1.4) * k; Z = g["SURF"]["pme", n]; Z = Z.max() - Z; o.append(T(U, 26, t, 18, g=700) + f'<rect x="{X(-1.4):.1f}" y="{Y(1):.1f}" width="{2.4*k:.1f}" height="{2.4*k:.1f}" fill="#F7F9F7" stroke="{FIL}"/>')
        for seuil, c in ((3, "#CFE5C9"), (1, "#5DA36C")):
            for i, l in enumerate(G):
                j = np.flatnonzero(Z[i] < seuil)
                for b in np.split(j, np.flatnonzero(np.diff(j) > 1) + 1) if len(j) else (): o.append(f'<rect x="{X(G[b[0]])-pas/2:.1f}" y="{Y(l)-pas/2:.1f}" width="{len(b)*pas:.1f}" height="{pas+.3:.1f}" fill="{c}"/>')
        for v in (-1, 0): o.append(f'<path d="M{X(v)} {Y(-1.4)}V{Y(1)}M{X(-1.4)} {Y(v)}H{X(1)}" stroke="{INK if v == 0 else FIL}" stroke-width="{1.2 if v == 0 else .8}" fill="none"/>')
        for v in (-1, 0, 1): o.append(T(X(v), 316, fr(v, 0), 15, INK2, "middle")); o.append(T(U - 8, Y(v) + 5, fr(v, 0), 15, INK2, "end") if q == 0 else "")
        r, l, _ = g["RES"]["pme", n]; P = [(r, l)] + ([(l, r)] if q == 0 else []); o += [f'<circle cx="{X(x):.1f}" cy="{Y(y):.1f}" r="7" fill="{ORA}"/>' for x, y in P]; o.append(T(U + 1.2 * k, 338, "ρ", 17, INK, "middle", 700))
    o.append(T(20, 170, "λ", 17, INK, "middle", 700))
    for x, c, t in ((120, ORA, "meilleur couple"), (330, "#5DA36C", "presque aussi bon"), (560, "#CFE5C9", "compatible avec les données")): o.append(f'<rect x="{x}" y="358" width="18" height="14" fill="{c}"/>' + T(x + 26, 371, t, 15, INK2))
    ecrire("eco3-collines", 900, 386, o, "Couples rho et lambda compatibles avec la densité de PME, selon les variables explicatives")
def opposes(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 330 / (y1 - y0); o = []; B = (.8, .95, 1.05, 1.25); E = g["ETUDE"]["ind"]
    for q, (t, v) in enumerate((("La vague, ρWy", E["vague"]), ("La pluie, λWu", E["pluie"]))):
        U = 16 + q * 440; o.append(T(U, 26, t, 18, g=700) + f'<g transform="translate({U-x0*k:.1f} {42-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], np.exp(v)): o.append(f'<path d="{w["d"]}" fill="{COUL[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
    for i, t in enumerate(("moins de × 0,80", "× 0,80 à 0,95", "× 0,95 à 1,05", "× 1,05 à 1,25", "× 1,25 et plus")): o.append(f'<rect x="{16+i*166}" y="390" width="22" height="16" fill="{COUL[i]}" stroke="#5F7770"/>' + T(44 + i * 166, 403, t, 15, INK2))
    ecrire("eco3-opposes", 860, 420, o, "Emploi industriel : la vague et la pluie estimées par le SAC, deux cartes opposées")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/08.py"))
    collines(g); opposes(g); (R / "js/eco3-08.json").write_text(json.dumps({"v": [np.flatnonzero(l).tolist() for l in g["C"]], "om": np.sort(g["om"]).round(9).tolist(), "pme": g["pme"].round(7).tolist(), "ind": g["ind"].round(7).tolist(), "u": (g["urb"] / 10).round(5).tolist(), "a": (g["ana"] / 10).round(5).tolist()}, separators=(",", ":")), encoding="utf8")
