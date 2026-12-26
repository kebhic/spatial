"""Figures du chapitre 8 et données de son atelier.   python volumes/ECO2/figures/08.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
ICI = Path(__file__).resolve().parent
s = importlib.util.spec_from_file_location("f03", ICI / "03.py"); f = importlib.util.module_from_spec(s); s.loader.exec_module(f)
from figures import T, INK, INK2, FIL, FOND, ORA, SEQ, R, ecrire
VERT = "#1F6B46"; v2 = lambda x, d=2: f"{x:.{d}f}".replace(".", ",").replace("-", "−")
def main():
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/08.py"))
    N, A, RES = g["noms"], g["A"], g["RES"]; liens = [(w > 0).sum() / 48 for w in A]; ordre = sorted(range(14), key=lambda k: liens[k]); h = 27; Y = lambda i: 84 + i * h; o = []
    for m, (v, t) in enumerate((("analphabetisme", "Analphabétisme"), ("urbanisation", "Urbanisation"))):
        r = RES[v]; X = lambda x, m=m: 250 + m * 390 + (x + .3) * 460; o.append(T(X(-.3), 28, t, 18, g=700) + T(X(-.3), 50, f"p corrigée du choix : {v2(r['pc'], 4 if m == 0 else 2)}", 15, INK2))
        for x in (-.2, 0, .2, .4): o.append(f'<path d="M{X(x):.0f} 66V{Y(14)-8}" stroke="{FIL}"/>' + T(X(x), Y(14) + 10, v2(x, 1), 14, INK2, "middle"))
        for i, k in enumerate(ordre):
            b = r["bande"][:, k]; c = VERT if r["p"][k] < .05 else FOND; o.append(f'<rect x="{X(b[0]):.1f}" y="{Y(i)-8}" width="{X(b[1])-X(b[0]):.1f}" height="16" fill="#DDE3E1"/><circle cx="{X(r["I"][k]):.1f}" cy="{Y(i)}" r="6" fill="{c}" stroke="{VERT if r["p"][k] < .05 else ORA}" stroke-width="2.4"/>')
            if m == 0: o.append(T(238, Y(i) + 5, N[k], 14, INK, "end"))
    o.append(T(20, Y(14) + 40, "Plein : p < 0,05. Vide : p > 0,05. Bande grise : 95 % des valeurs quand on mélange les wilayas au hasard.", 14, INK2))
    ecrire("eco2-courbe", 1000, Y(14) + 56, o, "Indice de Moran pour quatorze matrices et deux variables")
    r = RES["analphabetisme"]; X = lambda x: 250 + (x - .5) * 155; o = [T(20, 28, "Effet total estimé, analphabétisme", 18, g=700)]; h = 25; Y = lambda i: 62 + i * h
    for x in (1, 2, 3, 4): o.append(f'<path d="M{X(x):.0f} 46V{Y(14)-6}" stroke="{FIL}" stroke-width="{2 if x == 1 else 1}"/>' + T(X(x), Y(14) + 12, str(x), 14, INK2, "middle"))
    for i, k in enumerate(ordre):
        o.append(T(238, Y(i) + 5, N[k], 14, INK, "end", 700 if k == 0 else 400))
        if k == 0: a, b = (1 / (1 - q) for q in r["ic"]); o.append(f'<path d="M{X(a):.1f} {Y(i)}H{X(b):.1f}M{X(a):.1f} {Y(i)-6}v12M{X(b):.1f} {Y(i)-6}v12" stroke="{ORA}" stroke-width="3" fill="none"/>')
        o.append(f'<circle cx="{X(r["eff"][k]):.1f}" cy="{Y(i)}" r="6" fill="{VERT}"/>')
    o.append(T(20, Y(14) + 42, "Trait orange : intervalle de confiance à 95 % pour la contiguïté seule.", 14, INK2)); ecrire("eco2-effets", 900, Y(14) + 58, o, "Effet total estimé selon la matrice et intervalle de confiance pour la contiguïté")
    q = lambda a, d=4: [round(float(x), d) for x in a]
    (R / "js/eco2-08.json").write_text(json.dumps({"n": N, "l": q(liens, 1), "v": {v: {"I": q(r["I"]), "p": q(r["p"]), "e": q(r["eff"], 3), "b": [q(b) for b in r["bande"].T], "pc": round(float(r["pc"]), 4)} for v, r in RES.items()}}, ensure_ascii=False, separators=(",", ":")), encoding="utf8")
if __name__ == "__main__": main()
