"""Recalcule les nombres du chapitre 6 d'ECO4 et de ses corrigés.   python volumes/ECO4/code/06-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("06.py")))
Z, W, X, Y, L4, ETU, TAI, S48, MONDE, RARE, RAC, SEM, U4, c5 = (g[q] for q in "Z W X Y L4 ETU TAI S48 MONDE RARE RAC SEM U4 c5".split()); h = np.random.default_rng(13)
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
# Le lac et l'exercice 1
for y in ([5, 1, 3, 3], [6, 2, 2, 2]):
    y = np.array(y, float); egal(L4 @ y, [2, 4, 2, 4], 1e-12)
    for r, z in ((0, 32), (.25, 14), (.5, 0), (.75, -10), (2, 0)): e = y - r * L4 @ y; egal([e @ L4 @ e, (8 - 4 * r) * (4 - 8 * r)], [z, z], 1e-9)
egal(y - .5 * L4 @ y, [5, 0, 1, 0], 1e-12)
# Propositions : traces, moyenne nulle pour une loi asymétrique, borne et meilleur moment, covariance avec le signal
for B in Z.B: egal(np.trace(B), 0, 1e-9)
E = h.exponential(size=(48, 400000)) - 1; q = np.einsum("ij,ij->j", E, Z.B[1] @ E); assert abs(q.mean()) < 4 * q.std() / math.sqrt(400000)
n = 48; A = W @ np.linalg.inv(np.eye(n) - .5 * W); At = A - np.trace(A) / n * np.eye(n); iC = np.sum(At * At.T) + np.sum(At * At); egal(iC, np.sum(A * A.T) + np.sum(A * A) - 2 * np.trace(A) ** 2 / n, 1e-9)
for P in (W, W @ W - np.trace(W @ W) / n * np.eye(n), At, h.normal(size=(n, n)) * (1 - np.eye(n))): S = P + P.T; i = 2 * np.sum(S * A.T) ** 2 / np.sum(S * S); assert i <= iC + 1e-9 and (P is not At or abs(i - iC) < 1e-9)
E = h.normal(size=(n, 400000)); q = np.einsum("ij,ij->j", E, W @ E); egal(q.var() / (.5 * np.sum((W + W.T) ** 2)), 1, .02); v = Z.K[:, 0]; l = v @ E; assert abs(np.corrcoef(q, l)[0, 1]) < .01
E = h.exponential(size=(n, 400000)) - 1; P = Z.B[1]; q, l = np.einsum("ij,ij->j", E, P @ E), v @ E; egal(np.cov(q, l)[0, 1], 2 * v @ np.diag(P), .05)
assert all(.695 < ETU[q]["part"] < .765 for q in ETU); egal(RAC["industrie"], [.48, 2.50]); egal(RAC["industrie", "t"], [2.8, -.6], .06)
# Tableaux
for q, z in (("PME", [.18, .24, 1.18, .36, .51, .22, .25, .17]), ("industrie", [.58, .15, 1.08, .24, .75, .15, .52, .14]), ("eau", [.46, .16, .93, .31, .58, .16, .41, .17])): e = ETU[q]; egal([*e["carte"], *e["signal"], *e["tout"], *e["ml"]], z)
egal([ETU[q]["J"] for q in ETU], [12.8, 7.6, 6.4], .06); egal([ETU["PME"]["pJ"]], [.025], 6e-4); egal([ETU["industrie"]["pJ"], ETU["eau"]["pJ"]], [.18, .27]); egal(RARE["PME"], 1.4, .06); assert Z.q + 2 == 6
for k, z in ((("400 cases", "SAR"), [.5, .5, .5, 4, 5]), (("400 cases", "SEM"), [.5, 0, .39, 91, 8]), (("400 cases", "SLX"), [0, .47, .13, 90, 27])): m = MONDE[k]; egal([m["carte"], m["signal"], m["ml"]], z[:3]); egal([m["J"], m["sar"]], z[3:], .51)
for q, z in (("SAR", [.5, .62, 3]), ("SEM", [.5, .35, 9]), ("SLX", [.02, .45, 5])): m = MONDE["48 wilayas", q]; egal([m["carte"], m["signal"]], z[:2]); egal(m["J"], z[2], .51)
for n, z in ((100, [.154, .117, .095, .093]), (400, [.071, .058, .045, .044]), (900, [.050, .037, .031, .030])): egal([TAI[n][k]["dis"] for k in ("signal", "carte", "ensemble", "vraisemblance")], z, 6e-4)
egal(S48[1]["ensemble"]["cov"], 90, .51); egal([SEM[q][0] for q in SEM], [0, .37, .38])
# Corrigés 4, 5, 6, 7
a, b = .24 ** -2, .36 ** -2; egal([a, b, a + b], [17.4, 7.7, 25.1], .06); egal([(a * .18 + b * 1.18) / (a + b), 1 / math.sqrt(a + b), math.hypot(.24, .36)], [.49, .20, .43]); egal(1 / math.hypot(.24, .36), 2.3, .06)
P = L4 @ L4; egal([np.trace(P), *np.diag(P)], [2, .5, .5, .5, .5], 1e-12); V = np.array([[0, 1, 1, 1], [3, 0, 0, 0], [3, 0, 0, 0], [3, 0, 0, 0]]) / 3; P = V @ V; egal(np.diag(P), [1, 1 / 3, 1 / 3, 1 / 3], 1e-12); egal((np.diag(P) - .5) @ [4, 1, 1, 1], 1.5, 1e-12)
XX, n = U4.X, 400; y = XX[:, 1:] + np.linalg.solve(U4.I - .5 * U4.W, h.normal(size=(n, 2000))); H = U4.M @ U4.W @ XX[:, 1]; egal(np.median(H @ y / (H @ (U4.W @ y))), 0, .02); y = np.linalg.solve(U4.I - .5 * U4.W, h.normal(size=(n, 2000))); egal(np.median(U4.gmm(y, False)[0]), .5, .02)
pop = np.sort(c5["pop"]); egal([pop[0] / 1e3, pop[-1] / 1e6], [49, 3], .5)
print("Tous les nombres du chapitre 6 d'ECO4 et de ses corrigés sont confirmés.")
