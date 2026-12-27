"""Contrôle le site construit : liens internes, ancres, fichiers, taille.   python outils/verifier.py
   Avec --web, demande aussi à Crossref de confirmer le titre de chaque DOI."""
import json, re, sys, time, urllib.error, urllib.parse, urllib.request
from html.parser import HTMLParser
from registre import R, controler
S = R / "_site"; erreurs = controler()
class P(HTMLParser):
    def __init__(s): super().__init__(); s.ids, s.liens = set(), []
    def handle_starttag(s, t, a):
        a = dict(a)
        if a.get("id"): s.ids.add(a["id"])
        for k in ("href", "src"):
            if a.get(k): s.liens.append(a[k])
pages = {}
for f in S.rglob("*.html"): p = P(); p.feed(f.read_text(encoding="utf8")); pages[f.resolve()] = p
if not pages: sys.exit("Construisez d'abord le site : quarto render")
for f, p in pages.items():
    for l in p.liens:
        u = urllib.parse.urlsplit(l)
        if u.scheme or l.startswith("//"): continue
        c = urllib.parse.unquote(u.path)
        d = (S / c.removeprefix("/spatial/") if c.startswith("/spatial/") else f.parent / c).resolve() if c else f
        if d.is_dir(): d /= "index.html"
        if not d.is_file(): erreurs.append(f"{f.name} : {l} n'existe pas")
        elif u.fragment and d in pages and urllib.parse.unquote(u.fragment) not in pages[d].ids: erreurs.append(f"{f.name} : ancre {l} absente")
mo = sum(f.stat().st_size for f in S.rglob("*") if f.is_file()) / 1e6
if len(list(S.rglob("404.html"))) > 1: erreurs.append("le site contient une copie de lui-même")
if mo > 600: erreurs.append(f"site de {mo:.0f} Mo, plafond 600")
if "--web" in sys.argv:
    n = lambda s: re.sub(r"\W", "", s).lower()
    for k, c in re.findall(r"@\w+\{(\w+),(.*?)\n\}", (R / "bibliographie/references.bib").read_text(encoding="utf8"), re.S):
        g = lambda x: re.search(rf"  {x} = \{{+(.*?)\}}+,?\n", c + "\n")[1]
        if "  doi = " not in c: continue                # pas de DOI : la notice ne se contrôle pas chez Crossref
        for essai in range(6):                     # Crossref limite le rythme des demandes
            try: j = json.load(urllib.request.urlopen("https://api.crossref.org/works/" + g("doi"), timeout=30))["message"]; break
            except urllib.error.URLError: time.sleep(5)
        else: erreurs.append(f"{k} : Crossref n'a pas répondu"); continue
        if n(j["title"][0])[:40] not in n(g("title")): erreurs.append(f"{k} : titre différent chez Crossref")
print("\n".join(erreurs) or f"{len(pages)} pages, {sum(len(p.liens) for p in pages.values())} liens, {mo:.1f} Mo : aucun défaut."); sys.exit(bool(erreurs))
