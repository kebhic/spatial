"""Figures du chapitre 1.   python volumes/ECO2/figures/01.py      Aucun module à installer."""
import csv, importlib.util, json, sys
from collections import deque
from pathlib import Path
ICI = Path(__file__).resolve().parent
s = importlib.util.spec_from_file_location("f02", ICI / "02.py"); f = importlib.util.module_from_spec(s); s.loader.exec_module(f)
from figures import T, INK, INK2, FIL, FOND, ORA, SEQ, R, ecrire
RANG = ["#1F6B46", "#4C9560", "#8FC08E", "#C6DFBD", "#E1EEDB"]
def grilles():
    o = []; s = 38
    for m, (t, d) in enumerate((("Tour : un côté à la fois", lambda a, b: abs(a) + abs(b)), ("Reine : un côté ou un coin", lambda a, b: max(abs(a), abs(b))))):
        X = 30 + m * 330; o.append(T(X, 26, t, 17, g=700))
        for i in range(7):
            for j in range(7):
                k = d(i - 3, j - 3); c = ORA if k == 0 else RANG[k - 1] if k <= 3 else FOND
                o.append(f'<rect x="{X+j*s}" y="{42+i*s}" width="{s}" height="{s}" fill="{c}" stroke="#5F7770"/>' + (T(X + j * s + s / 2, 42 + i * s + 25, str(k), 16, FOND if k <= 2 else INK, "middle", 700) if k <= 3 else ""))
    ecrire("eco2-ordres-grille", 640, 325, o, "Ordres 1 à 3 autour d'une case, selon la tour et selon la reine")
def six():
    k, x0, y0 = 170, 2.585, 37.05; N = [("06", "Béjaïa"), ("10", "Bouira"), ("15", "Tizi Ouzou"), ("19", "Sétif"), ("34", "B. B. Arreridj"), ("18", "Jijel")]
    L = [(0, 1), (0, 2), (0, 5), (0, 3), (0, 4), (1, 2), (1, 4), (5, 3), (3, 4)]; O = [1, 1, 0, 2, 2, 2]; o, P = [], []
    for (c, n), r in zip(N, O):
        d, x, y = f.forme(c, k, x0, y0); P.append((x, y)); o.append(f'<path d="{d}" fill="{["#F0A27A", RANG[1], RANG[3]][r]}" stroke="#5F7770"/>')
    o += [f.lien(P[a], P[b]) for a, b in L] + [f.point(p) for p in P]
    for (c, n), r, (x, y) in zip(N, O, P): o.append(f.halo(x, y - 13, n, 15) + f.halo(x, y + 24, "départ" if r == 0 else f"ordre {r}", 13, g=400))
    print([(round(a), round(b)) for a, b in P]); ecrire("eco2-six", 560, 300, o, "Six wilayas, neuf liens, et leur ordre vu de Tizi Ouzou")
def carte():
    c = json.loads((R / "js/carte.json").read_text(encoding="utf8")); W = c["wilayas"]; x0, y0, x1, y1 = c["boite"]; k = 470 / (y1 - y0)
    d = [i for i, w in enumerate(W) if w["c"] == "06"][0]; o = {d: 0}; q = deque([d])
    while q:
        i = q.popleft()
        for j in W[i]["v"]:
            if j not in o: o[j] = o[i] + 1; q.append(j)
    P = ["#17492F", "#1F6B46", "#4C9560", "#8FC08E", "#B5D6AE", "#D5E8CE", "#EEF5EA"]
    z = [f'<g transform="translate({20-x0*k:.1f} {14-y0*k:.1f}) scale({k:.4f})">'] + [f'<path d="{w["d"]}" fill="{ORA if o[i]==0 else P[o[i]-1]}" stroke="#5F7770" stroke-width="1.3"/>' for i, w in enumerate(W)] + ["</g>"]
    n = [sum(v == r for v in o.values()) for r in range(8)]; z.append(T(560, 60, "Ordre vu de Béjaïa", 17, g=700))
    for r in range(8): z.append(f'<rect x="560" y="{78+r*30}" width="26" height="19" fill="{ORA if r==0 else P[r-1]}" stroke="#5F7770" stroke-width=".8"/>' + T(596, 93 + r * 30, "Béjaïa" if r == 0 else f"ordre {r} : {n[r]} wilayas", 15, INK2))
    ecrire("eco2-ordres-wilayas", 760, 500, z, "Ordre de contiguïté des 48 wilayas vu de Béjaïa")
if __name__ == "__main__": grilles(); six(); carte()
