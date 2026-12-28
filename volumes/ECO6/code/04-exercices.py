"""Recalcule les nombres du chapitre 4 d'ECO6 et de ses corrigés.   python volumes/ECO6/code/04-exercices.py"""
import contextlib, io, runpy
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("04.py")))
S3, S, C, W, E, FOR, SP, zp, z, d, recu, envoi, nom, voix, nat, rv, rn, w, CINQ, cum, ANN, total, t = (g[q] for q in "S3 S C W E FOR SP zp z d recu envoi nom voix nat rv rn w CINQ cum ANN total t".split())
I = np.eye(48); inv = np.linalg.inv; k = nom.index
def egal(a, b, tol=6e-3): assert np.allclose(a, b, atol=tol, rtol=0), (a, b)
egal(S3, [[7, 4, 1], [2, 8, 2], [1, 4, 7]], 1e-9); egal([np.trace(S3) / 3, 14 / 3], [7.33, 4.67]); assert recu.size == 48
# Propositions
b, q0 = 1.3, .45
for q in (.45, -.6): v = inv(I - q * W); s = v @ (b * I - .9 * W); c = b - .9 / q; egal(s, c * v - (c - b) * I, 1e-9); p = np.random.default_rng(0).dirichlet(np.ones(48)); egal((p @ s).sum(), (b - .9) / (1 - q), 1e-9); x = s - np.diag(np.diag(s)); egal(x.sum(0).mean(), x.sum(1).mean(), 1e-9)
assert max(v[1] for v in FOR.values()) < 1e-12; a = [g["trois"](E["industrie", "SAR"]["S"][j]) for j in (0, 1)]; egal([q[1] / q[0] for q in a], .947, 6e-4)
# Tableaux
egal([d.mean(), d.max(), d.min(), recu.mean(), recu.max(), recu.min(), envoi.mean(), envoi.max(), envoi.min()], [-.679, -.661, -.697, -.643, -.625, -.661, -.643, -.259, -1.097], 6e-4)
assert [nom[i] for i in (d.argmax(), d.argmin(), recu.argmax(), recu.argmin(), envoi.argmax(), envoi.argmin())] == ["Laghouat", "Guelma", "Guelma", "Laghouat", "Illizi", "El Bayadh"]; assert 4 < envoi.min() / envoi.max() < 4.5
egal([S[C > 0].mean(), z.mean(), np.median(z)], [-.095, -.014, -.001], 6e-4); assert np.searchsorted(cum, .5) + 1 == 139 and len(z) == 2256 and round(100 * 139 / 2256) == 6; assert 6.5 < recu.mean() / S[C > 0].mean() < 7
egal([zp.sum() / 48, zp[zp < 0].sum() / 48, zp[zp > 0].sum() / 48, E["PME", "SDM"]["r"]], [-.477, -.543, .067, -.296], 6e-4); assert (zp < 0).sum() == 1172 and (zp > 0).sum() == 1084; egal(ANN[:2], [-.538, .066], 6e-4)
for n, a, i, b, j in (("El Bayadh", .37, 1, .11, 35), ("Bouira", .34, 3, .53, 6), ("Alger", .23, 45, 1.32, 1), ("Illizi", .19, 48, .02, 47)): egal([voix[k(n)], nat[k(n)]], [a, b], .0051); assert (rv.index(k(n)) + 1, rn.index(k(n)) + 1) == (i, j), n
egal([voix.sum(), nat.sum()], 13.2, .051); egal(np.corrcoef(np.argsort(rv), np.argsort(rn))[0, 1], .14); assert C[k("Alger")].sum() == 3 and round(100 * w[k("Alger")]) == 16
x = g["x"]; egal(x, [-.891, -.131, -1.022], 6e-4); egal([g["L"].max(), g["L"].min()], [-.942, -1.112], 6e-4); assert 4.8 < recu.mean() / x[1] < 5.1; egal(S.sum(1), -1.322, 6e-4); egal(FOR["industrie", "SDM"][2][1], -.921, 6e-4)
egal([total, t.mean(), total - t.mean()], [2.101, 1.0826, 1.018], 6e-4); egal(1.96 * t.std(ddof=1) / 30 ** .5, .0009, 6e-5)
# Le direct sondé, contrôlé là où V existe : une grille de 40 x 40
m = 40; e = np.zeros((m * m, m, m)); e[np.arange(m * m), np.arange(m * m) // m, np.arange(m * m) % m] = 1; c = sum(np.pad(np.ones((m, m)), 1)[1 + a:m + 1 + a, 1 + b:m + 1 + b] for a, b in ((0, 1), (0, -1), (1, 0), (-1, 0)))
def Vm(x, r=.524):
    o = u = x
    for _ in range(40): u = r * g["Wg"](u, m, c); o = o + u
    return o
exact = np.trace(Vm(e).reshape(m * m, -1)) / m ** 2; q = np.random.default_rng(1).choice([-1., 1.], (400, m, m)); v = (q * Vm(q)).mean((1, 2)); egal(v.mean(), exact, 4 * v.std() / 20)
# Corrigés
s = 3 * inv(np.array([[1, -.5], [-.5, 1]])); egal(s, [[4, 2], [2, 4]], 1e-9); p = np.array([.8, .1, .1]); egal(p @ S3, [5.9, 4.4, 1.7], 1e-9); egal(S3.sum(0) / 3, [3.33, 5.33, 3.33]); egal([(p @ S3).sum()], 12, 1e-9)
egal([1 - .6 / .4, .4 / .6, -.5 * 1.05 + 1.5, .4 / .6 - .975, .3 * .7 / 5], [-.5, .67, .975, -.31, .042]); n = C.sum(1); v = inv(I - .524 * W); egal(n @ v, n / .476, 1e-9)
assert CINQ[0][3] == ["El Bayadh", "Sidi Bel Abbes", "Bouira", "Oum El Bouaghi", "Djelfa"] and CINQ[1][3] == ["Alger", "Blida", "Tipaza", "Boumerdes", "Bejaia"]; egal(CINQ[1][2] / CINQ[0][2], 3.3, .051)
print("Tous les nombres du chapitre 4 d'ECO6 et de ses corrigés sont confirmés.")
