"""Figures du chapitre 3 d'ECO3 et données de son atelier.   python volumes/ECO3/figures/03.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.fr
from figures import SEQ
VERT, BLEU = "#1F6B46", "#2F6FA8"
def portee(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 330 / (y1 - y0); o = []; W, V, b, bx = g["W"], g["V"], g["b"], g["bx"]; j = [w["n"] for w in f.CARTE["wilayas"]].index("Bouira"); pc = lambda v: 100 * (np.exp(-v / 10) - 1); B = (.01, .1, .5, 2)
    for q, (t, v) in enumerate((("SAR : l'effet rebondit", pc(V[:, j] * b[2])), ("SLX : il s'arrête aux voisines", pc(bx[2] * np.eye(48)[:, j] + bx[4] * W[:, j])))):
        U = 16 + q * 440; o.append(T(U, 26, t, 18, g=700) + f'<g transform="translate({U-x0*k:.1f} {42-y0*k:.1f}) scale({k:.4f})">')
        for i, (w, z) in enumerate(zip(f.CARTE["wilayas"], v)): o.append(f'<path d="{w["d"]}" fill="{ORA if i == j else SEQ[sum(z >= c for c in B)]}" stroke="#5F7770" stroke-width="1.4"/>')
        o.append("</g>")
    for i, t in enumerate(("moins de 0,01 %", "0,01 à 0,1", "0,1 à 0,5", "0,5 à 2", "2 et plus")): o.append(f'<rect x="{16+i*142}" y="390" width="22" height="16" fill="{SEQ[i]}" stroke="#5F7770"/>' + T(44 + i * 142, 403, t, 15, INK2))
    o.append(f'<rect x="726" y="390" width="22" height="16" fill="{ORA}" stroke="#5F7770"/>' + T(754, 403, "Bouira", 15, INK2)); ecrire("eco3-portee", 850, 420, o, "Portée d'une baisse de l'analphabétisme à Bouira, selon le SAR et le SLX")
def compare(g, x):
    X = lambda v: 330 + (v + 3) * 145; o = []; L = []
    for v, t in (("analphabétisme", "Analphabétisme"), ("urbanisation", "Urbanisation")):
        q, z = g["EFF"][v], x["EFF"][v]
        for n, c, p, m, e in (("direct", "idir", "direct", z[0], z[1]), ("indirect", "iind", "indirect", z[2], z[3]), ("total", "itot", "total", z[4], z[5])): L.append((f"{t} : direct" if n == "direct" else n, q[p], q[c], m, (m - x["T5"] * e, m + x["T5"] * e)))
    for v in (-3, -2, -1, 0): o.append(f'<path d="M{X(v)} 40V356" stroke="{INK if v == 0 else FIL}" stroke-width="{1.5 if v == 0 else .8}"/>' + T(X(v), 378, str(v).replace("-", "−"), 15, INK2, "middle"))
    for i, (t, b, I, m, J) in enumerate(L):
        y = 62 + i * 48 + (14 if i > 2 else 0); o.append(T(312, y + 5, t, 16, INK, "end", 700 if t == "total" else 400))
        for d, c, z, K in ((-8, ORA, b, I), (9, BLEU, m, J)): o.append(f'<path d="M{X(K[0]):.1f} {y+d}H{X(K[1]):.1f}" stroke="{c}" stroke-width="3.4"/><circle cx="{X(z):.1f}" cy="{y+d}" r="6.5" fill="{c}"/>')
    o += [f'<circle cx="340" cy="20" r="6.5" fill="{ORA}"/>', T(354, 25, "SAR", 15, INK2), f'<circle cx="420" cy="20" r="6.5" fill="{BLEU}"/>', T(434, 25, "SLX", 15, INK2), T(570, 402, "variation du logarithme, pour 10 points, intervalle à 95 %", 15, INK2, "middle")]; ecrire("eco3-sarslx", 840, 414, o, "Effets direct, indirect et total selon le SAR et le SLX")
def cercles(g):
    o = []; N = ("Chez soi", "Voisines", "2e cercle", "Plus loin")
    for i, t in enumerate(N):
        U = 60 + i * 165; o.append(T(U + 62, 262, t, 16, INK, "middle", 700))
        for d, c, v in ((0, ORA, g["CER"][i]), (64, BLEU, g["CSLX"][i])): h = v * 3.6; o.append(f'<rect x="{U+d}" y="{238-h:.1f}" width="56" height="{max(h, 1):.1f}" fill="{c}"/>' + T(U + d + 28, 230 - h, f"{v:.0f} %", 16, c, "middle", 700))
    o += [f'<path d="M40 238H710" stroke="{INK2}"/>', f'<rect x="60" y="284" width="18" height="14" fill="{ORA}"/>', T(86, 296, "SAR", 15, INK2), f'<rect x="150" y="284" width="18" height="14" fill="{BLEU}"/>', T(176, 296, "SLX", 15, INK2)]; ecrire("eco3-cercles", 740, 312, o, "Part de l'effet total par cercle de voisinage")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g, x = (runpy.run_path(str(ICI.parent / f"code/{k}.py")) for k in ("03", "02"))
    portee(g); compare(g, x); cercles(g); C = g["C"]
    (R / "js/eco3-03.json").write_text(json.dumps({"v": [[int(j) for j in np.flatnonzero(c)] for c in C], "sar": [round(float(q), 4) for q in (g["rho"], g["b"][2])], "slx": [round(float(q), 4) for q in (g["bx"][2], g["bx"][4])]}, separators=(",", ":")), encoding="utf8")
