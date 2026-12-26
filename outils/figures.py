"""Figures du dossier : famille des modèles, ordre des volumes, analphabétisme en 2008.
   python outils/figures.py     Produit images/*.svg, et images/*.pdf si rsvg-convert est installé."""
import csv, json, shutil, subprocess
from html import escape
from registre import R, V, B
INK, INK2, FIL, FOND, ORA, BLEU = "#14283A", "#47596A", "#B4C2C0", "#F7F9F7", "#C9500F", "#0B6170"
SEQ = ["#EEF5EA", "#C6DFBD", "#8FC08E", "#4C9560", "#1F6B46"]
F = 'font-family="Alegreya Sans, Fira Sans, Calibri, sans-serif"'
def T(x, y, s, t=15, c=INK, a="start", g=400, i=""): return f'<text x="{x:.1f}" y="{y:.1f}" font-size="{t}" fill="{c}" text-anchor="{a}" font-weight="{g}" {i}>{escape(s)}</text>'
def ecrire(nom, w, h, corps, titre):
    p = R / "images" / f"{nom}.svg"
    p.write_text(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" {F} role="img"><title>{escape(titre)}</title><rect width="{w}" height="{h}" fill="{FOND}"/>{"".join(corps)}</svg>', encoding="utf8")
    if shutil.which("rsvg-convert"): subprocess.run(["rsvg-convert", "-f", "pdf", "-o", p.with_suffix(".pdf"), p], check=True)

def modeles():
    P = {"GNS": (450, 50, "ρ, θ, λ"), "SAC": (150, 205, "ρ, λ"), "SDM": (450, 205, "ρ, θ"), "SDEM": (750, 205, "θ, λ"),
         "SAR": (150, 360, "ρ"), "SEM": (450, 360, "λ"), "SLX": (750, 360, "θ"), "Modèle linéaire": (450, 505, "aucun terme spatial")}
    A = [("GNS", "SAC", "θ = 0", .55), ("GNS", "SDM", "λ = 0", .5), ("GNS", "SDEM", "ρ = 0", .55), ("SAC", "SAR", "λ = 0", .5), ("SAC", "SEM", "ρ = 0", .27),
         ("SDM", "SAR", "θ = 0", .27), ("SDM", "SEM", "θ = −ρβ", .5), ("SDM", "SLX", "ρ = 0", .27), ("SDEM", "SEM", "θ = 0", .27), ("SDEM", "SLX", "λ = 0", .5),
         ("SAR", "Modèle linéaire", "ρ = 0", .5), ("SEM", "Modèle linéaire", "λ = 0", .5), ("SLX", "Modèle linéaire", "θ = 0", .5)]
    o, l = [], []
    for a, b, t, k in A:
        (x0, y0, _), (x1, y1, _) = P[a], P[b]; y0 += 27; y1 -= 27
        o.append(f'<path d="M{x0} {y0}L{x1} {y1}" stroke="{INK2}" stroke-width="1.4"/>')
        x, y = x0 + k * (x1 - x0), y0 + k * (y1 - y0); n = len(t) * 7.6 + 8
        l.append(f'<rect x="{x-n/2:.0f}" y="{y-11:.0f}" width="{n:.0f}" height="21" fill="{FOND}"/>' + T(x, y + 5, t, 15, BLEU, "middle"))
    for k, (x, y, s) in P.items():
        c = ORA if k == "SDM" else INK; w = 190 if " " in k else 128
        l.append(f'<rect x="{x-w/2}" y="{y-27}" width="{w}" height="54" fill="{FOND}" stroke="{c}" stroke-width="{2.6 if k=="SDM" else 1.5}"/>' + T(x, y - 3, k, 19, c, "middle", 700) + T(x, y + 17, s, 14, INK2, "middle"))
    l.append(f'<rect x="40" y="478" width="212" height="54" fill="none" stroke="{INK2}" stroke-dasharray="5 4"/>' + T(146, 501, "SMA", 17, INK, "middle", 700) + T(146, 520, "erreurs en moyenne mobile, à part", 13, INK2, "middle"))
    ecrire("modeles", 900, 560, o + l, "Emboîtement des modèles spatiaux, du modèle général au modèle linéaire")

def ordre():
    W, L, H = 236, 208, 38; o, bo, pos = [], [], {}
    col = {k: [c for b in ["ECO"] + [x for x in B if x != "ECO"] for c in V if V[c]["biblio"] == b and V[c]["vague"] == k] for k in range(1, 6)}
    for k, cs in col.items():
        x = 20 + (k - 1) * W; o.append(T(x, 28, f"Vague {k}", 18, INK, g=700))
        for j, c in enumerate(cs): pos[c] = (x, 48 + j * 52)
    haut = max(y for _, y in pos.values()) + 60
    for c, v in V.items():
        for p in v["prerequis"]:
            if p not in V: continue
            (x0, y0), (x1, y1) = pos[p], pos[c]; e = v["biblio"] == "ECO" and V[p]["biblio"] == "ECO"
            s = f'stroke="{ORA if e else FIL}" stroke-width="{2 if e else 1.1}" fill="none"'; y0 += H / 2; y1 += H / 2
            if x0 == x1: o.append(f'<path d="M{x0} {y0}C{x0-17} {y0} {x0-17} {y1} {x1} {y1}" {s}/>')
            else: o.append(f'<path d="M{x0+L} {y0}C{x0+L+28} {y0} {x1-28} {y1} {x1} {y1}" {s}/>')
    for c, (x, y) in pos.items():
        e = V[c]["biblio"] == "ECO"; t = V[c].get("court", V[c]["titre"])
        bo.append(f'<rect x="{x}" y="{y}" width="{L}" height="{H}" fill="{"#FBEDE4" if e else FOND}" stroke="{ORA if e else INK2}" stroke-width="{1.6 if e else 1}"/>' + T(x + 8, y + 15, c, 12, ORA if e else INK2, g=700) + T(x + 8, y + 31, t, 14.5))
    ecrire("ordre", 20 + 5 * W, haut, o + bo, "Ordre de production des volumes et prérequis")

def analphabetisme():
    c = json.loads((R / "js/carte.json").read_text(encoding="utf8"))
    t = {r["code"]: float(r["analphabetisme"]) for r in csv.DictReader((R / "donnees/algerie/wilayas_2008.csv").open(encoding="utf8"))}
    r = json.loads((R / "etudes/00-chaine/resultats_python.json").read_text(encoding="utf8"))["analphabetisme"]
    q = [15, 20, 25, 30]; x0, y0, x1, y1 = c["boite"]; k = 430 / (y1 - y0); o = [f'<g transform="translate({20-x0*k:.1f} {52-y0*k:.1f}) scale({k:.4f})">']
    for w in c["wilayas"]: o.append(f'<path d="{w["d"]}" fill="{SEQ[sum(t[w["c"]]>=s for s in q)]}" stroke="#5F7770" stroke-width="1.3"/>')
    o.append("</g>" + T(20, 28, "Taux d'analphabétisme, 2008 (%)", 17, g=700))
    for i, s in enumerate(["moins de 15", "15 à 20", "20 à 25", "25 à 30", "30 et plus"]):
        o.append(f'<rect x="20" y="{372+i*22}" width="22" height="15" fill="{SEQ[i]}" stroke="#5F7770" stroke-width=".8"/>' + T(49, 385 + i * 22, s, 14, INK2))
    W = c["wilayas"]; y = [t[w["c"]] for w in W]; m = sum(y) / 48; z = [v - m for v in y]; wz = [sum(z[j] for j in w["v"]) / len(w["v"]) for w in W]
    b = sum(a * d for a, d in zip(z, wz)) / sum(a * a for a in z); assert abs(b - r["I"]) < 1e-9
    X = lambda v: 755 + v * 14; Y = lambda v: 262 - v * 14
    o.append(T(560, 28, "Diagramme de Moran (écarts, en points)", 17, g=700))
    o.append(f'<path d="M560 {Y(0)}H970M{X(0)} 60V440" stroke="{FIL}" stroke-width="1.3"/><path d="M{X(-14.5):.0f} {Y(-14.5*b):.0f}L{X(14.5)} {Y(14.5*b):.0f}" stroke="{ORA}" stroke-width="2.4"/>')
    for a, d in zip(z, wz): o.append(f'<circle cx="{X(a):.1f}" cy="{Y(d):.1f}" r="4.6" fill="#1F6B46" fill-opacity=".72"/>')
    for v in (-10, 10): o.append(T(X(v), Y(0) + 19, f"{v:+d}".replace("-", "−"), 13, INK2, "middle") + T(X(0) - 7, Y(v) + 5, f"{v:+d}".replace("-", "−"), 13, INK2, "end"))
    o.append(T(970, Y(0) + 38, "la wilaya", 14, INK2, "end") + T(X(0) + 8, 72, "moyenne des voisines", 14, INK2) + T(970, 330, "pente = I de Moran = 0,265", 16, ORA, "end", 700))
    ecrire("analphabetisme", 990, 500, o, "Analphabétisme par wilaya en 2008 et diagramme de Moran")
if __name__ == "__main__": modeles(); ordre(); analphabetisme()
