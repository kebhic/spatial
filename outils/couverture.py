"""Couverture d'un manuel : le réseau des wilayas voisines (ECO2), la croissance des PME (ECO1), une vague partie de Béjaïa (ECO3), l'écho de chaque wilaya (ECO4), la fumée dans les résidus (ECO5), ce que chaque wilaya envoie (ECO6).   python outils/couverture.py ECO2"""
import csv, importlib.util, json, math, sys
from registre import R, V
from figures import T, INK, FOND, ORA, ecrire
c = sys.argv[1]; s = importlib.util.spec_from_file_location("f03", R / "volumes/ECO2/figures/03.py"); f = importlib.util.module_from_spec(s); s.loader.exec_module(f)
x0, y0, x1, y1 = f.CARTE["boite"]; k = .5; X, Y = 38 - x0 * k, 268 - y0 * k; NUIT, CLAIR, SOUS = {"ECO1": ("#14283A", "#A9C4D6", "Du premier indice de Moran à la première étude"), "ECO3": ("#2E1C36", "#D3BEDB", "Huit modèles, trois canaux, une question"), "ECO4": ("#3B1F1A", "#E6C9B4", "Entendre l'écho, choisir une méthode"), "ECO5": ("#2B2A14", "#DAD5A6", "Huit outils, trois études, un verdict"), "ECO6": ("#23272E", "#B9C7D3", "Du coefficient à la carte, en huit images")}.get(c, ("#12352B", "#C6DFBD", "Construire W, la normaliser, la choisir")); o = [f'<rect width="595" height="842" fill="{NUIT}"/>']; code = [p["code"] for p in f.PTS]
P = [(X + a * k, Y + b * k) for a, b in f.XY]; L = [(code.index(r["code_i"]), code.index(r["code_j"])) for r in csv.DictReader((R / "donnees/algerie/contiguite_48.csv").open(encoding="utf8"))]
if c == "ECO1":
    D = {(r["periode"], r["code"]): int(r["pme"]) for r in csv.DictReader((R / "donnees/pme/pme_48.csv").open(encoding="utf8"))}; g = [100 / 19 * math.log(D["2022-12", w] / D["2003-12", w]) for w in code]; r = sorted(g)
    o.append(f'<g transform="translate({X} {Y}) scale({k})">' + "".join(f'<path d="{w["d"]}" fill="{["#24425A", "#4A6B84", "#C98A66", "#E58A57", "#F6A66F"][min(4, r.index(v) * 5 // 48)]}" stroke="{NUIT}" stroke-width="2"/>' for w, v in zip(f.CARTE["wilayas"], g)) + "</g>")
elif c == "ECO4":          # écho de chaque wilaya, rho = 0,5
    import numpy as np
    A = np.zeros((48, 48))
    for i, j in L: A[i, j] = A[j, i] = 1
    W = A / A.sum(1, keepdims=True); g = np.diag(W @ np.linalg.inv(np.eye(48) - .5 * W)); N5 = ["#5A332B", "#84493A", "#B4684C", "#E0925F", "#F8C48C"]; r = sorted(g)
    o.append(f'<g transform="translate({X} {Y}) scale({k})">' + "".join(f'<path d="{w["d"]}" fill="{N5[min(4, r.index(v) * 5 // 48)]}" stroke="{NUIT}" stroke-width="2"/>' for w, v in zip(f.CARTE["wilayas"], g)) + "</g>")
elif c == "ECO5":          # contribution de chaque wilaya à l'indice de Moran des résidus, emploi industriel
    import numpy as np
    lire = lambda q: {r["code"]: r for r in csv.DictReader((R / "donnees" / q).open(encoding="utf8"))}; w8, ind = lire("algerie/wilayas_2008.csv"), lire("pme/industrie_2014.csv"); A = np.zeros((48, 48))
    for i, j in L: A[i, j] = A[j, i] = 1
    W = A / A.sum(1, keepdims=True); Z = np.array([[1, float(w8[q]["urbanisation"]), float(w8[q]["analphabetisme"])] for q in code]); y = np.log([float(ind[q]["emploi"]) / float(w8[q]["population"]) for q in code]); e = y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]; g = e * (W @ e) / e.var(); N5 = ["#46452A", "#67653C", "#8F8A52", "#E0A25F", "#F6C27A"]
    o.append(f'<g transform="translate({X} {Y}) scale({k})">' + "".join(f'<path d="{w["d"]}" fill="{N5[sum(v > s for s in (-.1, .1, .4, .8))]}" stroke="{NUIT}" stroke-width="2"/>' for w, v in zip(f.CARTE["wilayas"], g)) + "</g>")
elif c == "ECO6":          # ce que chaque wilaya envoie aux autres, rho = 0,524
    import numpy as np
    A = np.zeros((48, 48))
    for i, j in L: A[i, j] = A[j, i] = 1
    S = np.linalg.inv(np.eye(48) - .524 * A / A.sum(1, keepdims=True)); g = S.sum(0) - np.diag(S); N5 = ["#3A4350", "#4F6A7C", "#6E98A6", "#E39A62", "#F9C795"]; r = sorted(g)
    o.append(f'<g transform="translate({X} {Y}) scale({k})">' + "".join(f'<path d="{w["d"]}" fill="{N5[min(4, r.index(v) * 5 // 48)]}" stroke="{NUIT}" stroke-width="2"/>' for w, v in zip(f.CARTE["wilayas"], g)) + "</g>")
elif c == "ECO3":          # effet d'une hausse à Béjaïa dans un SAR, rho = 0,5
    N = 48; A = [[0.] * N for _ in range(N)]
    for i, j in L: A[i][j] = A[j][i] = 1.
    W = [[a / sum(r) for a in r] for r in A]; b = code.index("06"); u = [float(i == b) for i in range(N)]; e = u[:]
    for _ in range(60): u = [.5 * sum(a * z for a, z in zip(r, u)) for r in W]; e = [a + z for a, z in zip(e, u)]
    N5 = ["#4A3354", "#6E4B7C", "#9C6FA8", "#D8925F", "#F8B77E"]; g = [N5[sum(v > s for s in (.002, .012, .05, .5))] for v in e]
    o.append(f'<g transform="translate({X} {Y}) scale({k})">' + "".join(f'<path d="{w["d"]}" fill="{q}" stroke="{NUIT}" stroke-width="2"/>' for w, q in zip(f.CARTE["wilayas"], g)) + "</g>")
else:
    o.append(f'<g transform="translate({X} {Y}) scale({k})"><path d="{f.CARTE["pays"]}" fill="#1B4A3C" stroke="#8FC08E" stroke-width="1.6"/></g>')
    for a, b in L: o.append(f'<path d="M{P[a][0]:.1f} {P[a][1]:.1f}L{P[b][0]:.1f} {P[b][1]:.1f}" stroke="#C6DFBD" stroke-width="1" stroke-opacity=".75"/>')
    b = code.index("06")
    for i, p in enumerate(P): o.append(f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="{7 if i == b else 3.2}" fill="{"#F08A4B" if i == b else FOND}"/>')
t = V[c]["titre"].split(); z = {"ECO5": -4, "ECO6": -3}.get(c, -2); m = " ".join(t[:z]); q = " ".join(t[z:])
o += [T(48, 70, "SPATIAL", 17, CLAIR, g=700, i='letter-spacing="4"'), T(46, 136, m, 40, FOND, g=700), T(46, 182, q, 40, FOND, g=700), T(48, 216, SOUS, 19, "#F3B08A"),
      T(X + (x1 * k), 760, "", 1), T(48, 790, "Hicham Kebieche", 19, FOND, g=700), T(48, 812, "Université Abderrahmane Mira de Béjaïa", 14, CLAIR)]
ecrire(f"couverture-{c.lower()}", 595, 842, o, V[c]["titre"])
