"""ECO4, chapitre 3 : durée des calculs. Les durées changent d'un ordinateur à l'autre. Quelques minutes, 8 Go de mémoire.
   Depuis la racine du dépôt :  python volumes/ECO4/code/03-temps.py"""
import contextlib, io, os, runpy, time
from pathlib import Path
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(Path(__file__).with_name("03.py")))
Carte, carreaux, serie = g["Carte"], g["carreaux"], g["serie"]; h = np.random.default_rng(1)
def duree(f): t = time.perf_counter(); f(); return time.perf_counter() - t
print(f"{os.cpu_count()} coeurs. Secondes pour une valeur de rho (0,9), sauf le hasard, qui sert pour toutes.")
for c in (50, 20, 10, 5, 2):
    Z = Carte(carreaux(c)[1]); v = duree(Z.propres) if Z.n < 6000 else None; l = duree(lambda: Z.lu(.9)); s = duree(lambda: Z.traces(8)); m = duree(lambda: Z.hasard(h)); print(f"{c:>3} km, {Z.n:>7} carreaux : valeurs propres {'-' if v is None else format(v, '.2f')} ; factorisation {l:.3f} ; 8 traces exactes {s:.3f} ; hasard {m:.2f}", flush=True)
C = carreaux(10)[1]; P = ((C + C @ C + C @ C @ C) > 0).astype(float).tolil(); P.setdiag(0); P = P.tocsr(); P.eliminate_zeros(); Z = Carte(P); l = duree(lambda: Z.lu(.9)); m = duree(lambda: Z.hasard(h)); print(f" 10 km, voisins à trois pas : {Z.d.mean():.0f} voisins en moyenne ; factorisation {l:.2f} ; hasard {m:.2f}")
