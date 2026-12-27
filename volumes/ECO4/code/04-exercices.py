"""Recalcule les nombres du chapitre 4 d'ECO4 et de ses corrigés.   python volumes/ECO4/code/04-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("04.py")))
Z, W, X, Y, C, nom, ETU, S48, S400, SET, FRAG, CAU, ERR, LOIS, PETIT = (g[q] for q in "Z W X Y C nom ETU S48 S400 SET FRAG CAU ERR LOIS PETIT".split()); h = np.random.default_rng(11)
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
L3 = np.array([[0, 1, 0], [.5, 0, .5], [0, 1, 0]]); A = L3 @ np.linalg.inv(np.eye(3) - .5 * L3); egal(A, np.array([[1, 4, 1], [2, 2, 2], [1, 4, 1]]) / 3, 1e-9); egal(PETIT["ligne"][1:], [6 / 81, 8.59, 1.026]); egal(40 / 9 + 16 / 3 - 2 * (16 / 9) / 3, PETIT["ligne"][2], 1e-9); egal(PETIT["lac"][1:], [0, 8, 1], 1e-9); egal(PETIT["ville et 3 communes"][1:], [4 / 27, 280 / 27, 1.042], 6e-4); egal(PETIT["ville et 3 communes"][0], [2 / 3] + [2 / 9] * 3, 1e-9)
# Propositions : forme quadratique, équation centrée, marge de rho pour des chocs très asymétriques, variance
E = LOIS["exponentielle"]((5, 2000000)); B = h.normal(size=(5, 5)); q = np.einsum("ij,ij->j", E, B @ E); egal(q.var() / (np.sum(B * B) + np.sum(B * B.T) + 6 * np.sum(np.diag(B) ** 2)), 1, .03)
b, s2 = ETU["industrie"]["b"], ETU["industrie"]["m"][4]; E = math.sqrt(s2) * LOIS["log-normale"]((48, 200000)); y = np.linalg.solve(np.eye(48) - .5 * W, (X @ b)[:, None] + E); v, w = Z.M @ (W @ y), Z.M @ E; t = (v * w).sum(0) - (w * w).sum(0) / 45 * np.trace(Z.M @ Z.A(.5)); assert abs(t.mean()) < 4 * t.std() / math.sqrt(200000)
Q = g["ET"]; A = Q.A(.5); e = np.diag(A) - np.trace(A) / 400; B = A - np.trace(A) / 400 * np.eye(400); m = Q.M @ (3 * np.diag(A)); E = LOIS["exponentielle"]((400, 40000)); s = m @ E + np.einsum("ij,ij->j", E, B @ E); egal(s.var() / (m @ m + np.sum(B * B) + np.sum(B * B.T) + 6 * e @ e + 2 * 2 * m @ e), 1, .04); assert abs(m @ e) > 1; egal(LOIS["Student 5"]((400, 50000)).var(), 1, .01)
# Application
for q, z in (("PME", [1.12, 1.93, 17.5, .004, 33, .1740, .1743]), ("industrie", [.16, .40, .5, .028, 55, .1351, .1351]), ("eau", [.40, .22, 1.4, .013, 35, .1693, .1694])): e = ETU[q]; egal([e["m"][5], e["m"][6]], z[:2]); egal(e["jb"], z[2], .06); egal(e["disp"], z[3], 6e-4); egal(e["J"], z[4], .51); egal(e["m"][:2], z[5:], 6e-5)
egal([[ETU[q]["m"][0], ETU[q]["m"][2]] for q in ("PME", "industrie", "eau")], [[.174, .131], [.135, .107], [.169, .115]], 6e-4 + 1e-6); u = ETU["PME"]["u"]; o = np.argsort(-u); assert {nom[i] for i in o[:2]} == {"Tipaza", "Tindouf"} and u[o[1]] > 2.8
egal(math.exp(4 * .5625) + 2 * math.exp(3 * .5625) + 3 * math.exp(2 * .5625) - 6, 23.5, .06)
for l, z in (("normale", [94, 94, 93, 93]), ("Laplace", [95, 94, 79, 93]), ("Student 5", [95, 95, 75, 91]), ("exponentielle", [94, 94, 68, 91]), ("log-normale", [95, 94, 47, 85]), ("deux valeurs", [94, 95, 100, 97])): q = S400[l]; egal([q["cov"][0], q["pente"], *q["cs"]], z, .51)
assert all(90 <= q["cov"][0] <= 93 for q in S48.values()); q = S48["normale"]["cov"]; egal([q[0], q[2], q[3]], [92, 78, 87], .51); egal(SET["log-normale"]["cov"][:2], [90.5, 92.7], .06); egal([g["U"].A(.5).diagonal().var() * 400, Q.A(.5).diagonal().var() * 400], [.1, 12.6], .06); q = Q.A(.5).diagonal(); egal(q[0] / q[1], 9, 1e-9)
egal([CAU[0], CAU[2] / 100], [.49, .97]); egal(CAU[3:], [-9.4, 12.4], .06)
F = lambda q, n: FRAG[q][nom.index(n)]; egal([F("industrie", "Ghardaia"), F("industrie", "Alger"), F("PME", "Souk Ahras"), F("PME", "Alger")], [.25, .73, -.10, .57]); assert nom[np.argmin(FRAG["industrie"])] == "Ghardaia" and nom[np.argmax(FRAG["industrie"])] == "Alger" and (FRAG["industrie"] < ETU["industrie"]["r"]).sum() == 45
m = ERR[1]; egal(8 * (m[5] ** 2 + m[6] ** 2 / 4), 3.1, .06); assert abs(F("industrie", "Ghardaia") - ETU["industrie"]["r"]) > 1.96 * ETU["industrie"]["m"][0]; assert C[nom.index("Bejaia"), nom.index("Setif")]
# Corrigés 1, 5, 6, 7
egal([math.sqrt(1 + 3 * PETIT["ligne"][1] / PETIT["ligne"][2]), math.sqrt(5 / 2), math.sqrt(.5)], [1.013, 1.58, .71]); egal(math.sqrt(1 + 24 / 280), 1.042, 6e-4)
K = np.array([[0, .5, 0, .5], [.5, 0, .5, 0], [0, .5, 0, .5], [.5, 0, .5, 0]]); B = K @ np.linalg.inv(np.eye(4) - .5 * K); B -= np.trace(B) / 4 * np.eye(4); egal([np.sum(B * B), np.sum(B * B.T), np.abs(np.diag(B)).max()], [4, 4, 0], 1e-9)
v = np.exp(Y["industrie"]); i, j = nom.index("Ghardaia"), nom.index("Alger"); p = g["pop"]; egal([(v * p).sum() / p.sum(), v[i], v[j], 10 * v[i], 10 * v[j]], [15, 10, 29, 95, 288], .6); egal([v[C[i] > 0].min(), v[C[i] > 0].max(), v[C[j] > 0].min(), v[C[j] > 0].max()], [2, 8, 34, 57], .51); egal([1 / .75, 1 / .48, 1 / .27], [1.3, 2.1, 3.7], .06)
print("Tous les nombres du chapitre 4 d'ECO4 et de ses corrigés sont confirmés.")
