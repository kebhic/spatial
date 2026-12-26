"""Recalcule les nombres du chapitre 8 d'ECO3 et de ses corrigés.   python volumes/ECO3/code/08-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("08.py")))
LAC, RES, ETUDE, SIGNE, FORCE, SURF, W, C, om, S, pme, WX, R4 = (g[q] for q in "LAC RES ETUDE SIGNE FORCE SURF W C om S pme WX R4".split())
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
A, B, D, E = (.5, 0), (0, .5), (.5, .5), (.5, -.5); egal([LAC[k][0] for k in (A, B, D, E)], [[7, 2, 1, 2], [6, 0, 0, 0], [7, 2, 1, 2], [7, 2, 1, 2]]); egal([LAC[k][1] for k in (A, B, D, E)], [[7, 2, 1, 2], [7, 2, 1, 2], [9.67, 5.33, 3.67, 5.33], [7, 0, 1, 0]]); egal(1 / om.min(), -1.76)
# Propositions : compensation, rapport constant
I = np.eye(48); inv = np.linalg.inv; r, l = .6, -.35; H = inv(I - r * W) @ inv(I - l * W); Z, M = I * 0, I
for m in range(80): Z = Z + sum(r ** a * l ** (m - a) for a in range(m + 1)) * M; M = M @ W
egal(H, Z, 1e-12); egal(inv(I - r * W) @ inv(I + r * W), inv(I - r * r * W @ W), 1e-12); egal(6 * inv(np.eye(4) - .25 * R4 @ R4)[:, 1], [0, 7, 0, 1], 1e-9)
P = SURF["pme", "aucune variable"]; egal(P, P.T, 1e-9)
# Application
K = list(S); egal([RES["pme", k] for k in K], [[.72, -.42, 50.1], [-.49, .79, 46.2], [.66, -1.04, 29.5]], .051); egal([RES["pme", k][:2] for k in K], [[.72, -.42], [-.49, .79], [.66, -1.04]]); p, q = ETUDE["pme"], ETUDE["ind"]; egal([q["r"], q["l"], p["LR"], q["LR"]], [.70, -.41, 10.56, 5.92]); egal([p["p"], q["p"]], [.02, .11]); egal(RES["ind", K[2]][2], 74.8, .051)
def slx(y): e = y - WX @ (np.linalg.pinv(WX) @ y); return 12 + 48 * (math.log(e @ e / 48) + math.log(2 * math.pi) + 1)
egal([slx(pme), slx(g["ind"])], [21.2, 73.1], .051); egal([e[1] / e[0] for e in p["e"]], [1.57, 1.57]); egal(p["e"][0][:2], [-.07, -.10]); egal(q["cor"], -.63)
egal([[SIGNE[n, k][0] for n in (48, 484)] for k in ("SLX", "SAR", "SEM", "SAC")], [[83, 100], [24, 0], [5, 0], [8, 0]], .51); egal(SIGNE[48, "SLX"][3], -.91); egal(SIGNE[484, "SAC"][5], .09); egal([v for v in FORCE.values()], [[.30, .37, 33], [.21, .33, 27], [.12, .27, 23], [.06, .25, 21]], .51); egal([v[:2] for v in FORCE.values()], [[.30, .37], [.21, .33], [.12, .27], [.06, .25]])
i = g["nom"].index("Alger"); egal([math.exp(q["vague"][i]), math.exp(q["pluie"][i])], [2.71, .77]); i = g["nom"].index("Tamanrasset"); assert q["vague"][i] < 0 < q["pluie"][i]
# Corrigés 1 et 7
egal(2 / .4, 5, 1e-9); h = np.random.default_rng(3); M = h.random((48, 48)); np.fill_diagonal(M, 0); M /= M.sum(1, keepdims=True); a, b = .5, .2; egal((I - b * M) @ (I - a * W) - (I - a * M) @ (I - b * W), -(a - b) * (W - M), 1e-12)
print("Tous les nombres du chapitre 8 d'ECO3 et de ses corrigés sont confirmés.")
