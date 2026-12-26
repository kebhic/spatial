"""Recalcule les nombres du chapitre 2 d'ECO4 et de ses corrigés.   python volumes/ECO4/code/02-exercices.py"""
import contextlib, io, math, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("02.py")))
Z, Y, ETU, SANS, SIM, GRAND, nom, W, X = (g[q] for q in "Z Y ETU SANS SIM GRAND nom W X".split()); I = np.eye(48); h = np.random.default_rng(5)
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
S = lambda r: 5 - 8 * r + 5 * r * r; L = lambda r: math.log((1 - r * r) / S(r)); egal(g["DEUX"], [.5, .8], 1e-3); egal([[math.log(1 - r * r), S(r), L(r)] for r in (0, .25, .5, .75)], [[0, 5, -1.61], [-.06, 3.31, -1.26], [-.29, 2.25, -1.10], [-.83, 1.81, -1.42]])
# Propositions : profil, information (variance simulée sur une grande carte), équation ajustée centrée
y = Y["industrie"]; r = .3; b, s2 = Z.pentes(y, r); full = lambda b, s: np.log(1 - r * Z.om).sum() - 24 * math.log(2 * math.pi * s) - ((y - r * W @ y - X @ b) ** 2).sum() / (2 * s); m = full(b, s2); assert all(full(b + d, s2 * math.exp(t)) < m for d, t in zip(h.normal(size=(50, 3)) * .1, h.normal(size=50) * .1)); u, v = Z.restes(y[:, None]); egal(48 * s2, ((u - r * v) ** 2).sum(), 1e-9)
e = ETU["industrie"]; A = Z.A(.5); n = 48; eta = X @ e["b"]; F = np.block([[np.array([[np.sum(A * A.T) + np.sum(A * A) + (A @ eta) @ (A @ eta) / .2]]), (X.T @ A @ eta)[None] / .2, np.array([[np.trace(A) / .2]])], [(X.T @ A @ eta)[:, None] / .2, X.T @ X / .2, np.zeros((3, 1))], [np.array([[np.trace(A) / .2]]), np.zeros((1, 3)), np.array([[n / (2 * .2 ** 2)]])]]); egal(1 / np.linalg.inv(F)[0, 0], sum(Z.info(.5, e["b"], .2)), 1e-6)
c = SIM[.5]; q = np.linalg.solve(I - .5 * W, eta[:, None] + math.sqrt(.2) * h.normal(size=(48, 200000))); u, v = Z.restes(q); w = u - .5 * v; t = (v * w).sum(0) - (w * w).sum(0) / 45 * np.trace(Z.M @ A); assert abs(t.mean()) < 4 * t.std() / math.sqrt(200000); k = (v * w).sum(0) - (w * w).sum(0) / 48 * np.trace(A); assert k.mean() < -10 * k.std() / math.sqrt(200000)
egal(GRAND[400]["dml"], .038, 1e-3)
# Application
for q, z in (("PME", [.25, .17, -.09, .59, -.13, .60, 1.67, .32]), ("industrie", [.52, .14, .26, .79, .23, .77, 10.89, .58]), ("eau", [.41, .17, .08, .74, .05, .72, 5.00, .48])): e = ETU[q]; egal([e["r"], e["se"], *e["wald"], *e["prof"], e["LR"], e["aj"]], z)
egal([[ETU[q]["sig"], ETU[q]["geo"]] for q in ("PME", "industrie", "eau")], [[6.7, 26.4], [11.6, 43.2], [1.1, 33.8]], .06); egal([ETU[q]["c"].sum() for q in ETU], 0, 2e-2)
o = lambda q, s: [nom[i] for i in np.argsort(-s * ETU[q]["c"])]; assert o("eau", 1)[:3] == ["Illizi", "Adrar", "Tamanrasset"] and o("industrie", 1)[0] == "Bechar" and o("industrie", -1)[0] == "Alger"; egal([SANS[k] for k in ("Bechar", "Alger", "eau")], [.47, .58, .18])
i, j, l = (nom.index(k) for k in ("Illizi", "Tamanrasset", "Adrar")); assert g["C"][i, j] and g["C"][j, l] and not g["C"][i, l]
e = ETU["industrie"]; egal([(e["r"] / e["se"]) ** 2, e["s2"]], [15.06, .207]); egal([1 / (1 - q) for q in e["prof"]], [1.3, 4.4], .06)
for r, z in ((0, [-.07, -.01, 91.6, 93.6]), (.3, [.22, .28, 91.5, 92.8]), (.5, [.42, .47, 91.7, 92.7]), (.8, [.73, .77, 90.9, 90.8])): q = SIM[r]; egal([q["ml"], q["aj"]], z[:2]); egal([q["wald"], q["prof"]], z[2:], .06); assert .06 < r - q["ml"] < .085 and 88 < q["waj"] < 92 and q["pics"] == 1
for n, z in ((49, [.47, .49, 93.4, 94.5]), (144, [.49, .49, 94.5, 94.6]), (400, [.50, .50, 94.7, 94.6])): q = GRAND[n]; egal([q["ml"], q["aj"]], z[:2]); egal([q["wald"], q["prof"]], z[2:], .06)
# Corrigés 1, 3, 4, 5, 7, 8
t = np.arange(-.999, 1, .0001); egal(t[np.argmax(np.log(1 - t * t) - np.log(10 - 12 * t + 10 * t * t))], 1 / 3, 1e-3); egal([.25 - 1.96 * .174, .25 + 1.96 * .174], [-.09, .59])
for a, b in h.normal(size=(20, 2)): p, q = a * a + b * b, a * b; z = t[np.argmax(np.log(1 - t * t) - np.log((1 + t * t) * p - 4 * t * q))]; egal(2 * z / (1 + z * z), 2 * q / p, 1e-3)
w = np.array([1, 0, 0, -1.]); f = lambda r: 4 * ((w / (1 - r * w)) ** 2).sum() / 2 - 2 * (w / (1 - r * w)).sum() ** 2 / 4; egal([f(.5), f(0)], [8, 4], 1e-9); egal([1 / math.sqrt(96), 1 / math.sqrt(48)], [.10, .14]); egal([3 / 48, 10 / 48, math.sqrt(38 / 48), 1 / .07], [.06, .21, .89, 14.3], .02)
print("Tous les nombres du chapitre 2 d'ECO4 et de ses corrigés sont confirmés.")
