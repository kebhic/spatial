"""Figures du chapitre 2 d'ECO1 et données de son atelier.   python volumes/ECO1/figures/02.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI / "01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK, INK2, FIL, FOND, ORA, ecrire, VERT, fr = a.f, a.R, a.T, a.INK, a.INK2, a.FIL, a.FOND, a.ORA, a.ecrire, a.VERT, a.fr
from figures import SEQ
BLEU = "#2F6FA8"; CZ = {"Nord": BLEU, "Hauts-Plateaux": ORA, "Sud": "#B58A12"}
def six():
    y = [3, 5, 4, 10, 9, 11]; o = []; X = lambda i, m: 60 + m * 440 + i * 62
    for m, (t, v, b) in enumerate((("Les valeurs : deux blocs", y, 7), ("Après retrait de la moyenne de chaque région", [-1, 1, 0, 0, -1, 1], 0))):
        o.append(T(X(0, m) - 40, 26, t, 17, g=700)); k = 13 if m == 0 else 46; Y = lambda x: 160 - (x - b) * k; o.append(f'<path d="M{X(0,m)-24} 160H{X(5,m)+24}" stroke="{FIL}" stroke-width="2"/>')
        for i, x in enumerate(v): c = BLEU if i < 3 else ORA; o.append((f'<path d="M{X(i,m)} 160V{Y(x)}" stroke="{c}" stroke-width="2.5" stroke-dasharray="4 3"/>' if x != b else "") + f'<circle cx="{X(i,m)}" cy="{Y(x)}" r="8" fill="{c}"/>' + T(X(i, m), Y(x) + (-15 if x >= b else 26), fr(x, 0) if m == 0 else ("+" if x > 0 else "") + fr(x, 0), 15, c, "middle", 700) + T(X(i, m), 262, "ABCDEF"[i], 15, INK, "middle", 700))
        o.append(T(X(0, m) - 40, 290, "Moran : 0,47" if m == 0 else "Moran : −0,75", 15, INK2))
    ecrire("eco1-six", 880, 306, o, "Six villes en deux régions, avant et après retrait des moyennes de région")
def main():
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/02.py"))
    y, u, zone, REG = g["y"], g["u"], g["zone"], g["REG"]; X = lambda v: 60 + (v - 25) * 7.6; Y = lambda v: 330 - (v - 8) * 8; o = [T(20, 26, "Trois zones, trois droites", 17, g=700)]
    for v in (30, 50, 70, 90): o.append(f'<path d="M{X(v)} 50V330" stroke="{FIL}" stroke-width=".8"/>' + T(X(v), 350, str(v), 14, INK2, "middle"))
    for v in (10, 20, 30, 40): o.append(f'<path d="M60 {Y(v)}H640" stroke="{FIL}" stroke-width=".8"/>' + T(52, Y(v) + 5, str(v), 14, INK2, "end"))
    o.append(T(350, 372, "population urbaine, en %", 14, INK2, "middle") + T(66, 46, "analphabétisme, en %", 14, INK2))
    for i in range(48): o.append(f'<circle cx="{X(u[i]):.1f}" cy="{Y(y[i]):.1f}" r="4.6" fill="{CZ[zone[i]]}" fill-opacity=".85"/>')
    for i, (z, (c, b, _, s)) in enumerate(REG.items()):
        x = [v for v, k in zip(u, zone) if k == z]; x0, x1 = min(x), max(x); o.append(f'<path d="M{X(x0):.1f} {Y(c+b*x0):.1f}L{X(x1):.1f} {Y(c+b*x1):.1f}" stroke="{CZ[z]}" stroke-width="3.4"/>')
        o.append(f'<circle cx="672" cy="{90+i*62}" r="7" fill="{CZ[z]}"/>' + T(688, 95 + i * 62, z.replace("-", " "), 16, INK, g=700) + T(688, 116 + i * 62, "pente " + ("+" if b > 0 else "") + fr(b, 2), 15, INK2))
    ecrire("eco1-pentes", 850, 386, o, "Analphabétisme et urbanisation : une droite par zone")
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 400 / (y1 - y0); o = []; e, m = g["e"], y - g["e"]; bm = (18, 22, 26, 30)
    for q, (t, sous, v) in enumerate((("Ce que disent les zones", f"{100*g['part']:.0f} % de la dispersion", m), ("Ce qui reste", f"Moran : {fr(g['Ie'], 3)}, p = {fr(g["PERM"]["reste"], 3)}", e))):
        U = 16 + q * 480; o.append(T(U, 26, t, 18, g=700) + T(U, 48, sous, 15, INK2) + f'<g transform="translate({U-x0*k:.1f} {66-y0*k:.1f}) scale({k:.4f})">')
        for w, x in zip(f.CARTE["wilayas"], v): o.append(f'<path d="{w["d"]}" fill="{SEQ[sum(x >= b for b in bm)] if q == 0 else a.COUL[sum(x >= b for b in a.BORNES)]}" stroke="#5F7770" stroke-width="1.3"/>')
        o.append("</g>")
    for i, (c, t) in enumerate(((1, "Sud 19,4 %"), (2, "Nord 22,0 %"), (3, "H. Plateaux 27,8 %"))): o.append(f'<rect x="{16+i*125}" y="484" width="22" height="16" fill="{SEQ[c]}" stroke="#5F7770"/>' + T(43 + i * 125, 497, t, 14, INK2))
    for i, t in enumerate(("< −5", "−5 à −2", "−2 à 2", "2 à 5", "5 et +")): o.append(f'<rect x="{496+i*92}" y="484" width="20" height="16" fill="{a.COUL[i]}" stroke="#5F7770"/>' + T(521 + i * 92, 497, t, 14, INK2))
    ecrire("eco1-zones", 976, 512, o, "Moyennes de zone et écarts qui restent, analphabétisme 2008")
    (R / "js/eco1-02.json").write_text(json.dumps({"y": [float(v) for v in y], "z": [g["NZ"].index(q) for q in zone]}, separators=(",", ":")), encoding="utf8")
if __name__ == "__main__": six(); main()
