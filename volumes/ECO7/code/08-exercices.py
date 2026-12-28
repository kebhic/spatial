"""Recalcule les nombres du chapitre 8 d'ECO7 et de ses corrigés.   python volumes/ECO7/code/08-exercices.py"""
import contextlib, io, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("08.py")))
X6, YN, YS, pN, pS, pM, s0, s1, F6, RU, SEU, PV, FA, EC, INF, S15, VA, TROIS, tot, nom, ZR, FO, F45, SF, PF, S45, P45, PU, MF, mm = (g[q] for q in "X6 YN YS pN pS pM s0 s1 F6 RU SEU PV FA EC INF S15 VA TROIS tot nom ZR FO F45 SF PF S45 P45 PU MF mm".split())
def egal(a, b, tol=5.1e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
c = lambda z: z - z.mean(); p = lambda x, y: c(x) @ c(y) / (c(x) @ c(x))
# À la main
egal([YN.mean(), YS.mean(), pN, pS, pM, s1, s0], [10, 5, 3, -1, 1, 3, 19]); egal(F6, 10.7, .051); egal([c(YN) - 3 * c(X6), c(YS) + c(X6)], [(.5, -1, .5), (-.5, 1, -.5)])
h = np.random.default_rng(2); t = h.standard_t(2, size=2000000); egal(np.quantile(t ** 2, .95), 18.5, .4)
# Propositions
a, b = h.normal(size=9), h.normal(size=14); ya, yb = 2 * a + h.normal(size=9), -a.mean() + .5 * b + h.normal(size=14); sa, sb = c(a) @ c(a), c(b) @ c(b); q = (sa * p(a, ya) + sb * p(b, yb)) / (sa + sb); D = np.zeros((23, 3)); D[:9, 0] = 1; D[9:, 1] = 1; D[:, 2] = np.r_[a, b]; r = np.linalg.lstsq(D, np.r_[ya, yb], rcond=None); egal(r[0][2], q, 1e-9); S1 = sum(((c(y) - p(x, y) * c(x)) ** 2).sum() for x, y in ((a, ya), (b, yb))); egal(r[1][0] - S1, sa * sb / (sa + sb) * (p(a, ya) - p(b, yb)) ** 2, 1e-8); egal([1 - .95 ** k for k in (3, 12, 48)], [.14, .46, .91])
# L'élan dans le temps
k = "époques séparées"; egal(RU[k][7], [.90, .63, 52.1], .051); assert RU[k][:, 2].argmax() == 7; egal([EC.mean(), SEU[k]], [.13, 47], .5); egal(EC.mean(), .13); egal([FA[k][0], FA[k][1], PV[k]], [64, 100, 2], .51); k = "effets communs"; egal([FA[k][0], FA[k][1]], [7, 29], .51); egal([SEU[k], RU[k][:, 2].max()], [7.6, .7], .051); egal(RU[k][6, :2], [.91, .90]); k = "sans les trois wilayas"; egal([RU[k][:, 2].max(), SEU[k], PV[k]], [15, 46, 96], .51)
i = nom.index; egal([INF[i(n)] for n in ("Tissemsilt", "Naâma", "Tamanrasset")], [21, 14, 9], .51); assert set(np.argsort(-INF)[:3]) == {i(n) for n in S15}
egal([S15[n][1:3] for n in ("Tissemsilt", "Naâma", "Tamanrasset")], [(2411, 3006), (2885, 2493), (2913, 2553)]); egal([100 * VA[i(n)] for n in S15], [25, -14, -12], .51); egal([100 * VA[~TROIS].min(), 100 * VA[~TROIS].max()], [1, 5], .51); w = tot[1] / tot[0]; egal(100 * (w - 1), 3, .5); egal([2411 * w, 2885 * w, 2913 * w], [2490, 2980, 3010], 5)
ECH, RAD = g["ECH"], g["RAD"]; egal(ECH[7], 17, .51); assert ECH.max() < 47; assert [RAD["2011-12", "Tissemsilt"], RAD["2014-12", "Tissemsilt"], RAD["2019-12", "Naâma"], RAD["2019-12", "Tissemsilt"]] == ["580", "388", "499", "85"]
egal([PU[.93], PU[.90], PU["r", .30], PU["r", .15]], [89, 100, 91, 33], .51)
# Zones et fenêtres
egal(ZR["dates communes"][0], [.909, .897, .887], 6e-4); egal(ZR["dates par zone"][0], [.901, .905, .890], 6e-4); egal([ZR[n][j] for n in ("dates communes", "dates par zone") for j in (1, 2)], [12.3, 6.9, .2, 7.7], .06); egal(ZR["dates communes"][3], .4, .051)
J = [0, 3, 6, 9, 10, 11, 12]; egal(FO[J, 0], [-.12, 0, -.01, .07, .10, .21, .24]); egal(F45[J, 0], [-.05, -.01, .05, .13, .23, .25, .24]); egal([FO[:, 1].max(), SF, F45[:, 1].max(), S45], [7.7, 8.4, 8.9, 8.3], .051); egal([PF, P45], [6, 4], .51)
# Corrigés
x, y, z = np.array([1, 2, 3.]), np.array([2, 5, 5.]), np.array([6, 5, 7.]); egal([p(x, y), p(x, z)], [1.5, .5]); S1 = sum(((c(v) - p(x, v) * c(x)) ** 2).sum() for v in (y, z)); S0 = sum(((c(v) - c(x)) ** 2).sum() for v in (y, z)); egal([S1, S0, (S0 - S1) / (S1 / 2)], [3, 4, .67]); egal(1.95 * (1 / 8 - 1 / 11), .07); egal([2411 + 2885 + 2913, 3006 + 2493 + 2553], [8209, 8052]); egal([2493 / 2411, 3006 / 2885], [1.03, 1.04])
print("Tous les nombres du chapitre 8 d'ECO7 et de ses corrigés sont confirmés.")
