"""ECO4, chapitre 5 : durée des doubles moindres carrés sur 578 364 carreaux de 2 km (données simulées).   python volumes/ECO4/code/05-temps.py"""
import contextlib, io, runpy, time
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("03.py")))
W = g["Carte"](g["carreaux"](2)[1]).W; n = W.shape[0]; h = np.random.default_rng(5); x = h.normal(size=n); u = x + h.normal(size=n); y = u.copy()
for _ in range(60): y = .5 * (W @ y) + u
t = time.perf_counter(); v = W @ y; a = W @ x; X = np.column_stack([np.ones(n), x]); H = np.column_stack([X, a, W @ a]); p = H @ np.linalg.lstsq(H, v, rcond=None)[0]; r = np.linalg.lstsq(np.column_stack([p, X]), y, rcond=None)[0]; print(f"{n} carreaux : rho {r[0]:.3f} (vraie valeur 0,5), {time.perf_counter() - t:.2f} seconde")
