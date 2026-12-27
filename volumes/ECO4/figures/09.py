"""Figures du chapitre 9 d'ECO4 et données de son atelier.   python volumes/ECO4/figures/09.py      Demande numpy et scipy, environ trois minutes."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
from figures import SEQ
CH = ["#FDF6F1", "#F9D9C6", "#F3B08A", "#E07B3E", "#A63F08"]
def tournoi(g):
    M = (("influence", "influence", ""), ("influence, variable faible", "variable", "faible"), ("influence, chocs irréguliers", "chocs", "irréguliers"), ("influence, chocs inégaux", "chocs", "inégaux"), ("rien", "rien", ""), ("cause cachée (SEM)", "cause", "cachée"), ("effet direct (SLX)", "effet", "direct"), ("les deux (SDEM)", "les deux", "")); o = [T(210 + 4 * 41, 26, "avec influence", 17, INK, "middle", 700), T(556 + 4 * 41, 26, "sans influence", 17, INK, "middle", 700)]
    X = lambda j: 210 + j * 82 + (18 if j > 3 else 0)
    for j, (m, u, v) in enumerate(M): o += [T(X(j) + 40, 52, u, 15, INK2, "middle"), T(X(j) + 40, 70, v, 15, INK2, "middle")]
    for i, k in enumerate(g["METHODES"]):
        y = 82 + i * 46; o.append(T(198, y + 28, k[0].upper() + k[1:], 16, INK, "end", 700))
        for j, (m, *_) in enumerate(M): e = g["TOUR"]["48", m][k]["err"]; c = sum(e >= b for b in (.13, .2, .35, .5)); b = e == min(q["err"] for q in g["TOUR"]["48", m].values()); o.append(f'<rect x="{X(j)}" y="{y}" width="80" height="44" fill="{CH[c]}" stroke="{INK if b else "#FFFFFF"}" stroke-width="{3 if b else 1}"/>' + T(X(j) + 40, y + 28, fr(e, 2), 17, "#FFFFFF" if c == 4 else INK, "middle", 700 if b else 400))
    o.append(T(210, 382, "Case entourée : la plus petite erreur de la colonne", 15, INK2)); ecrire("eco4-tournoi", 892, 396, o, "Erreur médiane de six méthodes dans huit mondes, 48 wilayas")
def mondes(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 250 / (y1 - y0); o = []; e = g["c5"]["ETU"]["industrie"]; E = np.random.default_rng(2026).normal(size=(48, 1)); D = g["mondes"](g["W"], g["X"], e["b"], e["s2"], g["CAS"]["48"][4], 1 / g["pop"], E)
    for j, (m, t) in enumerate((("influence", "Influence"), ("cause cachée (SEM)", "Cause cachée"), ("effet direct (SLX)", "Effet direct"))):
        y = D[m][0][:, 0]; q = np.quantile(y, (.2, .4, .6, .8)); X, Yy = 14 + j * 310, 46; o.append(T(X, 26, t, 18, g=700) + f'<g transform="translate({X-x0*k:.1f} {Yy-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], y): o.append(f'<path d="{w["d"]}" fill="{SEQ[sum(z >= b for b in q)]}" stroke="#5F7770" stroke-width="1.6"/>')
        o.append("</g>")
    for i, t in enumerate(("le plus faible", "", "", "", "le plus élevé")): o.append(f'<rect x="{330+i*52}" y="312" width="50" height="14" fill="{SEQ[i]}" stroke="#5F7770"/>')
    o += [T(322, 325, "faible", 15, INK2, "end"), T(596, 325, "élevé", 15, INK2)]; ecrire("eco4-mondes", 930, 338, o, "Trois résultats simulés avec les mêmes chocs : influence, cause cachée, effet direct")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/09.py"))
    tournoi(g); mondes(g); u = g["c5"]["urb"]; (R / "js/eco4-09.json").write_text(json.dumps({"o": np.round(np.linalg.eigvals(g["W"]).real, 6).tolist(), "x": np.round((u - u.mean()) / u.std(), 5).tolist()}, separators=(",", ":")), encoding="utf8")
