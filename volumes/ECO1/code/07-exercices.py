"""Recalcule les nombres du chapitre 7 et de ses corrigés.   python volumes/ECO1/code/07-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("07.py")))
sans, aide, avant, vu, ec, RES, LOG, VOI, SIM, COR, A, P, x, proj, dens, apr, SAI, W, code = (g[q] for q in "sans aide avant vu ec RES LOG VOI SIM COR A P x proj dens apr SAI W code".split())
def egal(a, b, tol=6e-4): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal([vu[:3].mean(), vu[3:].mean(), ec(vu), ec(sans), avant[:3].mean(), avant[3:].mean(), ec(vu) - ec(avant)], [11, 4, 7, 5, 7, 2, 2]); egal(3 + 2 / 3, 3.67, 5e-3)
# Propositions 4.3 et 4.4, par simulation
h = np.random.default_rng(1); u, v, m = h.normal(size=(3, 10 ** 6)); D = u < 0; d = (m + v) - (m + u); egal(d[D].mean() - d[~D].mean(), 2 * math.sqrt(2 / math.pi), .01); egal(2 * math.sqrt(2 / math.pi), 1.60, 5e-3)
D = (h.random((48, 40000)) < .5).astype(float); y = 2 * D - .8 * W @ D + h.normal(size=D.shape); egal((y * D).sum() / D.sum() - (y * (1 - D)).sum() / (1 - D).sum(), 2, .01); egal(2 * np.ones(48) - .8 * W @ np.ones(48), 1.2)
# Application
egal([A["2011-06"].sum(), A["2013-06"].sum(), proj.sum()], [151298, 270288, 118990]); egal(COR, [.85, .80, .89], 5.1e-3); T = {"densité fin 2014": (1.17, .45, 1.76, .47), "densité fin 2003": (.56, .16, .68, .19), "croissance 2003-2010 (avant)": (-.32, .18, .04, .18), "croissance 2010-2014 (après)": (-.12, .16, -.17, .18), "double différence": (.20, .22, -.20, .22)}
for k, q in T.items(): egal(RES[k], q, 6e-3)
egal([LOG[2003], LOG[2014]], [8.3, 5.6], .05); assert x.argmax() == SAI; egal(x[SAI], 10.5, .05); s = P["2010-12"][SAI] / P["2009-12"][SAI]; egal(1 - s, .23, 5e-3)
egal([VOI[k][0] for k in VOI], [-1.26, -.05, 1.21], 5e-3); egal([VOI[k][1] for k in VOI], [.43, .40, .52], 6e-3); egal([VOI[k][2] for k in VOI], [.003, .90, .013], 4e-3); egal(list(SIM.values()), [(.5, .5, .5, .5), (0, 2.09, 0, 0), (0, -.70, 0, .70), (0, 1.38, .69, 0)], 6e-3)
b, e = RES["croissance 2010-2014 (après)"][:2]; egal([b - 2.013 * e, b + 2.013 * e], [-.44, .20], 5e-3); egal((18942 + 56527 + 13285) / 333042, .27, 5e-3); top = [code[i] for i in np.argsort(-x)[:5]]; assert set(top) == {"20", "37", "33", "24", "40"}
# Corrigés
egal([6 - 11, 3 - 11, 3 - 8], [-5, -8, -5]); egal([3 + 2 / 3, 3 + 1, 3], [3.67, 4, 3], 5e-3)                                                  # 1, 3
a, b = dens(2003).mean(), dens(2014).mean(); egal([a, b], [6.2, 14.8], .05); egal([14.8 / 6.2, 1.17 / .56, .56 / 6.2, 1.17 / 14.8], [2.4, 2.1, .089, .079], .05); egal([.56 / 6.2, 1.17 / 14.8], [.090, .079])   # 4
egal(VOI["croissance après"][0] - VOI["croissance avant"][0], VOI["double différence"][0], 1e-9)                                                  # 5
print("Tous les nombres du chapitre 7 et de ses corrigés sont confirmés.")
