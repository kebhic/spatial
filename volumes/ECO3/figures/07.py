"""Figure du chapitre 7 d'ECO3 et données de son atelier.   python volumes/ECO3/figures/07.py      Demande numpy."""
import contextlib, importlib.util, io, json, os, runpy
from pathlib import Path
import numpy as np
ICI = Path(__file__).resolve().parent; s = importlib.util.spec_from_file_location("g01", ICI.parents[1] / "ECO1/figures/01.py"); a = importlib.util.module_from_spec(s); s.loader.exec_module(a)
f, R, T, INK2, COUL, ecrire = a.f, a.R, a.T, a.INK2, a.COUL, a.ecrire
def parts(g):
    x0, y0, x1, y1 = f.CARTE["boite"]; k = 255 / (y1 - y0); o = []; B = (.8, .95, 1.05, 1.25); D = g["DEC"]
    for q, (t, v) in enumerate((("Elle-même", D["elle-même"]), ("Ses voisines", D["ses voisines"]), ("Ce qui reste", D["erreurs voisines"] + D["elle seule"]))):
        U = 10 + q * 292; o.append(T(U, 26, t, 18, g=700) + f'<g transform="translate({U-x0*k:.1f} {42-y0*k:.1f}) scale({k:.4f})">')
        for w, z in zip(f.CARTE["wilayas"], np.exp(v)): o.append(f'<path d="{w["d"]}" fill="{COUL[sum(z >= b for b in B)]}" stroke="#5F7770" stroke-width="1.6"/>')
        o.append("</g>")
    for i, t in enumerate(("moins de × 0,80", "× 0,80 à 0,95", "× 0,95 à 1,05", "× 1,05 à 1,25", "× 1,25 et plus")): o.append(f'<rect x="{16+i*170}" y="322" width="22" height="16" fill="{COUL[i]}" stroke="#5F7770"/>' + T(44 + i * 170, 335, t, 15, INK2))
    ecrire("eco3-parts", 880, 352, o, "Densité de PME de chaque wilaya : part liée à elle-même, à ses voisines, et reste")
if __name__ == "__main__":
    os.chdir(R)
    with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(str(ICI.parent / "code/07.py"))
    parts(g); (R / "js/eco3-07.json").write_text(json.dumps({"t": np.exp(g["TOT"]).round(3).tolist(), "p": [np.exp(v).round(3).tolist() for v in g["DEC"].values()]}, separators=(",", ":")), encoding="utf8")
