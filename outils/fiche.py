"""Compile la fiche d'une page d'un volume et la range dans telechargements/.   python outils/fiche.py ECO3"""
import shutil, subprocess, sys
from registre import R
c = sys.argv[1]; d = R / "volumes" / c / "diaporamas"; q = shutil.which("quarto") or sys.exit("Quarto est introuvable.")
subprocess.run([q, "render", "fiche.qmd"], cwd=d, check=True); p = R / "telechargements" / f"{c}-fiche.pdf"; shutil.move(d / p.name, p); print(p.relative_to(R))
