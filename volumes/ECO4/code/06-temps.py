"""ECO4, chapitre 6 : durée des moments généralisés sur 578 364 carreaux de 2 km (données simulées).   python volumes/ECO4/code/06-temps.py"""
import contextlib, io, runpy, time
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("03.py")))
W = g["Carte"](g["carreaux"](2)[1]).W.tocsr(); n = W.shape[0]; h = np.random.default_rng(6); x = h.normal(size=n); u = x + h.normal(size=n); y = u.copy()
for _ in range(60): y = .5 * (W @ y) + u
t = time.perf_counter(); X = np.column_stack([np.ones(n), x]); Wt = W.T.tocsr(); reste = lambda v: v - X @ np.linalg.solve(X.T @ X, X.T @ v)
a, v = reste(y), W @ y; b = reste(v); H = np.column_stack([reste(W @ x), reste(W @ (W @ x))]); HH = np.linalg.inv(H.T @ H); w2 = W.multiply(Wt).sum(); S = W.multiply(W).sum(); Wa, Wb = W @ a, W @ b; Ta, Tb = Wt @ a, Wt @ b
q = lambda r: ((a - r * b) @ (Wa - r * Wb), (Ta - r * Tb) @ (Wa - r * Wb) - w2 / n * ((a - r * b) @ (a - r * b))); W2 = W @ W; T = np.array([[S + w2, (W.multiply(W2).sum() + W.multiply(W2.T).sum())], [0, W2.multiply(W2).sum() + W2.multiply(W2.T).sum() - 2 * w2 ** 2 / n]]); T[1, 0] = T[0, 1]; T = np.linalg.inv(T); G = np.linspace(-.99, .99, 199); s2 = 1.
for pas in range(3): c = [(lambda m, z: m @ T @ m / s2 ** 2 + z @ HH @ z / s2)(np.array(q(r)), H.T @ (a - r * b)) for r in G]; r = G[int(np.argmin(c))]; s2 = ((a - r * b) ** 2).mean(); G = np.linspace(r - .01, r + .01, 41) if pas == 0 else np.linspace(r - .001, r + .001, 41)
print(f"{n} carreaux : rho {r:.4f} (vraie valeur 0,5), {time.perf_counter() - t:.1f} secondes")
