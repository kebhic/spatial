"""Contrôle, construit et envoie le site sur la branche gh-pages.   python outils/publier.py "message"
Les sources se déposent à part, sur main."""
import shutil, subprocess, sys
from registre import R
D = R.parent / f"{R.name}-pages"     # hors du projet : dedans, Quarto recopierait le site dans le site
def git(*a, ou=D): return subprocess.run(["git", *a], cwd=ou, check=True, capture_output=True, text=True, encoding="utf8").stdout.strip()
def main():
    q = shutil.which("quarto") or sys.exit("Quarto est introuvable.")
    subprocess.run([sys.executable, R / "outils/generer.py"], cwd=R, check=True)     # avant Quarto : un nouveau chapitre a besoin de ses morceaux
    subprocess.run([q, "render"], cwd=R, check=True)
    subprocess.run([sys.executable, R / "outils/verifier.py"], check=True)
    depot = git("remote", "get-url", "origin", ou=R)
    if not (D / ".git").is_dir():
        D.mkdir(exist_ok=True); git("init", "-b", "gh-pages"); git("remote", "add", "origin", depot)
        if git("ls-remote", "--heads", "origin", "gh-pages"): git("fetch", "--depth", "1", "origin", "gh-pages"); git("reset", "--hard", "FETCH_HEAD")
    else: git("fetch", "origin", "gh-pages"); git("reset", "--hard", "FETCH_HEAD")
    for c in ("user.name", "user.email"): git("config", c, git("config", c, ou=R))
    for x in D.iterdir():
        if x.name != ".git": shutil.rmtree(x) if x.is_dir() else x.unlink()
    shutil.copytree(R / "_site", D, dirs_exist_ok=True); (D / ".nojekyll").touch(); git("add", "-A")
    if not git("status", "--porcelain"): return print("Rien de nouveau à publier.")
    git("commit", "-m", sys.argv[1] if len(sys.argv) > 1 else "Mise à jour du site"); git("push", "origin", "HEAD:gh-pages")
    print("Envoyé : https://kebhic.github.io/spatial/ se met à jour en quelques minutes.")
if __name__ == "__main__": main()
