"""Lit et contrôle le registre. Python 3.11 ou plus récent, sans module à installer."""
import tomllib
from pathlib import Path
R = Path(__file__).resolve().parent.parent
def lire(n): return tomllib.loads((R / "registre" / f"{n}.toml").read_text(encoding="utf8"))
B, V, N, X = lire("bibliotheques"), lire("volumes"), lire("niveaux"), lire("externes")
ETATS = {"planifie": "Planifié", "developpement": "En développement", "disponible": "Disponible"}
for v in V.values(): v.setdefault("etat", "planifie"); v.setdefault("pages", {})
LUS = [(c, int(k), p) for c, v in V.items() for k, p in v["pages"].items()]      # chapitres lisibles
def de(b): return [c for c, v in V.items() if v["biblio"] == b]
def chapitres(cs): return sum(len(V[c]["chapitres"]) for c in cs)
def etat(b):
    e = [V[c]["etat"] for c in de(b)]
    return "disponible" if all(x == "disponible" for x in e) else "planifie" if all(x == "planifie" for x in e) else "developpement"
def chemin(cible):
    """Volumes à lire avant `cible`, dans un ordre possible, prérequis externes compris."""
    vu, o = set(), []
    def va(c, pile=()):
        if c in pile: raise ValueError("cycle : " + " > ".join((*pile, c)))
        if c in vu: return
        for p in V.get(c, {}).get("prerequis", []): va(p, (*pile, c))
        vu.add(c); o.append(c)
    va(cible); return o
def controler():
    e = []
    for c, v in V.items():
        if v["biblio"] not in B: e.append(f"{c} : bibliothèque inconnue")
        if v["etat"] not in ETATS: e.append(f"{c} : état inconnu")
        if not v["chapitres"] or len(set(v["chapitres"])) != len(v["chapitres"]): e.append(f"{c} : chapitres absents ou répétés")
        e += [f"{c} : niveau {n} inconnu" for n in v["niveaux"] if n not in N]
        for p in v["prerequis"]:
            if p not in V and p not in X: e.append(f"{c} : prérequis {p} inconnu")
            elif p in V and V[p]["vague"] > v["vague"]: e.append(f"{c} : produit avant son prérequis {p}")
        e += [f"{c} : page {p}.qmd absente" for p in v["pages"].values() if not (R / f"{p}.qmd").is_file()]
        if v["pages"] and v["etat"] == "planifie": e.append(f"{c} : planifié, mais un chapitre est déclaré lisible")
        if "manuel" in v and not (R / v["manuel"]).is_file(): e.append(f"{c} : manuel déclaré, PDF absent")
        if v["etat"] == "disponible" and not (R / "telechargements" / f"{c}.pdf").is_file(): e.append(f"{c} : déclaré disponible, PDF absent")
        try: chemin(c)
        except ValueError as x: e.append(str(x))
    return e
if __name__ == "__main__":
    e = controler(); print("\n".join(e) or f"Registre correct : {len(B)} bibliothèques, {len(V)} volumes, {chapitres(V)} chapitres."); raise SystemExit(bool(e))
