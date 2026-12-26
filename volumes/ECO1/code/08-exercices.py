"""Recalcule les nombres du chapitre 8 et de ses corrigés.   python volumes/ECO1/code/08-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("08.py")))
b5, e5, s5, I5, SANS5, h5, ATT, TX, PAYS, y, nom, PRI, MOR, CON, SANS, REB, HOR, val, P, X, mco, ecart = (g[q] for q in "b5 e5 s5 I5 SANS5 h5 ATT TX PAYS y nom PRI MOR CON SANS REB HOR val P X mco ecart".split())
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal([b5[1], s5, b5[1] - 3.1824 * s5, b5[1] + 3.1824 * s5, I5, e5 @ e5, h5[0]], [-.7, .41, -2.01, .61, -.26, 5.1, .6]); egal(e5, [-.4, -.7, 2, -.3, -.6]); egal([SANS5[0], SANS5[4], SANS5[2]], [-.9, -.4, -.7])
# Propositions, par simulation
h = np.random.default_rng(3); z = h.normal(size=10 ** 6); egal((abs(z + 2.8) > 1.96).mean(), .80); egal(((z - 5 - 1.96) > -5).mean(), .025, 1e-3); egal(1 - .95 ** 20, .64)
direct = [np.linalg.lstsq(np.delete(X, i, 0), np.delete(y, i), rcond=None)[0][1] for i in range(48)]; egal(SANS, direct, 1e-8)
# Application
egal([np.mean(ATT), 2.8 * np.mean(ATT)], [1.58, 4.4], .05); assert [int(val(a, "creations").sum()) for a in TX] == [34642, 28428, 19160, 27443, 37565]; egal(list(PAYS.values()), [60.2, 44.2, 28.5, 39.8, 52.1], .05); assert (y < 0).all(); egal(1 - 19160 / 28428, 1 / 3, .01)
o = np.argsort(y)[:5]; assert [nom[i] for i in o] == ["Adrar", "Tissemsilt", "Mila", "El Bayadh", "Guelma"]; egal(y[o], [-39, -39, -35, -34, -32], .5)
egal([*PRI, PRI[0] - 2.0141 * PRI[1], PRI[0] + 2.0141 * PRI[1]], [.47, .95, -1.44, 2.38]); egal([*MOR["y"], *MOR["résidus"]], [-.07, .69, -.03, .49]); K = list(CON); egal(CON[K[0]], (1.77, 1.05)); egal([SANS.min(), SANS.max()], [-.14, .75]); assert (nom[SANS.argmin()], nom[SANS.argmax()]) == ("Adrar", "Mostaganem"); egal(CON[K[6]], (-2.12, 2.80))
assert "sans les 0" in K[2] and "sans les 0" in K[4] and not ecart.any(); egal([HOR["sans El Bayadh"][0], HOR["sans les quatre wilayas"][0]], [.46, .57]); assert HOR["sans les quatre wilayas"][2] == 4
S = [CON[K[i]][0] for i in (1, 3, 5, 7, 8)] + [v[0] for v in HOR.values()]; assert len(S) == 7 and min(S) > -.25 and max(S) < .65; assert g["NC"] == 114 and g["NET"] == 2; egal(abs(g["tv"]).max(), 2.05); egal([g["AUM"], 100 * g["PM"]], [66, 64], .5)
# Corrigés
egal([1000 * 180 / 3600, 1000 * 100 / 4000, 100 / 180 - 1], [50, 25, -.44]); egal(2 / 2.8, .714); assert round(48 * (1.58 / .714) ** 2) == 235                                         # 1, 4
egal([math.log(.5) / math.log(.95), 1 - .95 ** 114, math.log(.34) / math.log(.95)], [13.5, .997, 21], .05); egal(.05 / 114, .0004, 5e-5)                                          # 5, 6
i = nom.index("El Bayadh"); egal(1000 * 23 / P[2019][i], 6.6, .05); y2 = y.copy(); y2[i] = 1000 * 23 / P[2019][i] - TX[2019][i]; egal([y[i], y2[i]], [-34.1, -27.5], .05); egal(mco(X, y2)[0][1], .47)          # 7
print("Tous les nombres du chapitre 8 et de ses corrigés sont confirmés.")
