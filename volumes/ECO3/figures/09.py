"""Figures du chapitre 9 d'ECO3 et données de son atelier.   python volumes/ECO3/figures/09.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.ORA, a.ecrire, a.fr
from figures import SEQ
VERT, BLEU = "#1F6B46", "#2F6FA8"
def plages(g):
    o = []; S = g["RES"]
    for q, (t, z, v, L, a0, b0) in enumerate((("La vague ρ", "zr", "r", ("SAR", "SDM", "SAC", "GNS"), -1.4, 1), ("La pluie λ", "zl", "l", ("SEM", "SDEM", "SAC", "GNS"), -1.4, 1), ("L'effet total", "zT", None, ("SLX", "SDEM", "SDM", "GNS"), -1.4, 1))):
        U = 78 + q * 286; X = lambda x: U + (x - a0) / (b0 - a0) * 190; o.append(T(U, 26, t, 18, g=700))
        for x in (-1, 0, 1): o.append(f'<path d="M{X(x):.1f} 42V226" stroke="{INK if x == 0 else FIL}" stroke-width="{1.3 if x == 0 else .8}"/>' + T(X(x), 246, fr(x, 0), 15, INK2, "middle"))
        for i, m in enumerate(L):
            r = S["pme", m]; lo, hi = r[z]; y = 66 + i * 44; c = ORA if m == "GNS" else BLEU; x = r["e"][2] if v is None else r[v]; o.append(T(U - 10, y + 5, m, 16, INK, "end", 700 if m == "GNS" else 400) + f'<path d="M{X(max(lo, a0)):.1f} {y}H{max(X(hi), X(max(lo, a0)) + 2):.1f}" stroke="{c}" stroke-width="7" opacity=".45"/><circle cx="{X(x):.1f}" cy="{y}" r="7" fill="{c}"/>')
    ecrire("eco3-plages", 870, 260, o, "Valeurs compatibles de rho, de lambda et de l'effet total selon le modèle, densité de PME")
def desaccord(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 350 / (y1 - y0); B = (1.2, 1.35, 1.5, 1.75); o = [f'<g transform="translate({30-x0*k:.1f} {20-y0*k:.1f}) scale({k:.4f})">']
    for w, z in zip(f.CARTE["wilayas"], g["ECART"]): o.append(f'<path d="{w["d"]}" fill="{SEQ[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.3"/>')
    o.append("</g>" + T(480, 90, "Prévision la plus haute", 17, INK, g=700) + T(480, 112, "divisée par la plus basse", 17, INK, g=700))
    for i, t in enumerate(("moins de 1,20", "1,20 à 1,35", "1,35 à 1,50", "1,50 à 1,75", "1,75 et plus")): o.append(f'<rect x="480" y="{134+i*30}" width="24" height="18" fill="{SEQ[i]}" stroke="#5F7770"/>' + T(514, 149 + i * 30, t, 16, INK2))
    ecrire("eco3-desaccord", 720, 386, o, "Désaccord entre les prévisions des huit modèles, densité de PME")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/09.py"))
    plages(g); desaccord(g); r = lambda z: [round(float(v), 2) for v in z]; J = {}
    for n, y in (("pme", g["pme"]), ("ind", g["ind"])):
        J[n] = {"y": r(np.exp(y)), "m": {"".join(map(str, c)): {"n": m, "k": q["k"], "aic": round(float(q["aic"]), 1), "aicc": round(float(q["aicc"]), 1), "eqm": round(float(q["eqm"]), 2), "w": round(float(100 * g["RES"][n, "poids"][i])), "r": round(float(q["r"]), 2), "l": round(float(q["l"]), 2), "t": round(float(q["t"]), 2), "e": r(q["e"]), "zT": r(q["zT"]), "p": r(np.exp(g["PREV"][n, m]))} for i, (m, c) in enumerate(g["FAMILLE"].items()) for q in (g["RES"][n, m],)}}
    (R / "js/eco3-09.json").write_text(json.dumps(J, separators=(",", ":"), ensure_ascii=False), encoding="utf8")
