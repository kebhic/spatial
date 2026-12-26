"""Compile le diaporama d'un chapitre et le range dans telechargements/.   python outils/diaporama.py ECO2 2"""
import shutil, subprocess, sys
from registre import R
c, k = sys.argv[1], int(sys.argv[2]); d = R / "volumes" / c / "diaporamas"
q = shutil.which("quarto") or sys.exit("Quarto est introuvable.")
subprocess.run([q, "render", f"{k:02}.qmd"], cwd=d, check=True)
p = R / "telechargements" / f"{c}-{k:02}-diaporama.pdf"; p.parent.mkdir(exist_ok=True)
shutil.move(d / p.name, p); print(p.relative_to(R))
