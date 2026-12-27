"""Écrit dans _gen/ les morceaux de pages déduits du registre. Lancé par Quarto avant chaque rendu."""
import json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from registre import R, B, V, N, X, ETATS, de, chapitres, etat, chemin, controler, LUS
G = R / "_gen"; G.mkdir(exist_ok=True)
def ecrire(n, t):
    p = G / n
    if not p.is_file() or p.read_text(encoding="utf8") != t: p.write_text(t, encoding="utf8", newline="\n")
def niv(c): return ", ".join(V[c]["niveaux"])
def pl(n, m): return f"{n} {m}{'s' if n > 1 else ''}"
def html(s): return "\n```{=html}\n" + s + "\n```\n"
def nom(p): return f'<a href="catalogue.html#{p.lower()}">{V[p]["titre"]}</a>' if p in V else f'<a href="{X[p]["adresse"]}">{X[p]["titre"]}</a> ({X[p]["site"]})'
erreurs = controler()
if erreurs: sys.exit("Registre incorrect :\n" + "\n".join(erreurs))
r = json.loads((R / "etudes/00-chaine/resultats_python.json").read_text(encoding="utf8"))

# Accueil
li = "".join(f'<li class="{"pilier" if b == "ECO" else ""}"><span class="num">{x["numero"]}</span><a href="{"econometrie-spatiale.html" if b == "ECO" else "catalogue.html#" + b.lower()}">{x["titre"]}</a><span class="q">{x["question"]}</span><span class="n">{pl(len(de(b)), "volume")}, {pl(chapitres(de(b)), "chapitre")}</span></li>' for b, x in B.items())
dispo = [c for c, v in V.items() if v["etat"] == "disponible"]
ET = [("Licence", ["L1", "L2", "L3"], "Lire une carte, construire une matrice de voisinage, mesurer une première autocorrélation."),
      ("Master", ["M1", "M2"], "Choisir, estimer, tester et interpréter un modèle spatial sur des données réelles."),
      ("Doctorat", ["D"], "Identifier un effet spatial, traiter panels et réseaux, publier un travail reproductible."),
      ("Postdoctorat", ["PD"], "Concevoir un estimateur, écrire un package, étendre un résultat publié.")]
par = "".join(f'<div><h3>{t}</h3><p>{d}</p><p><a href="parcours.html#{t.lower()}">{pl(sum(bool(set(v["niveaux"]) & set(ns)) for v in V.values()), "volume")}</a></p></div>' for t, ns, d in ET)
lus = (f'<li><strong>{pl(len(LUS), "chapitre")} à lire</strong>, en première version : ' + " ; ".join(f'<a href="{p}.html">{V[c]["chapitres"][k - 1]}</a>' for c, k, p in LUS) + ".</li>\n") if LUS else ""
ecrire("accueil.qmd", html(f"""
<section class="bande"><h2>Ce que vous pouvez utiliser aujourd'hui</h2>
<p>La bibliothèque vient d'ouvrir. {"Les premiers manuels attendent une relecture." if not dispo else pl(len(dispo), "manuel") + " paru" + ("s" if len(dispo) > 1 else "") + "."} Sont disponibles :</p>
<ul>
{lus}
<li><a href="donnees.html">Les limites des 48 wilayas, leur table de contiguïté et trois indicateurs du recensement de 2008</a>, avec leur documentation.</li>
<li><a href="donnees.html#étude-00-de-la-carte-à-lindice-de-moran">Une première étude reproductible</a> : de la carte à l'indice de Moran, en Python et en R.</li>
<li><a href="econometrie-spatiale.html">La carte des modèles spatiaux</a>, avec leurs équations et leurs effets.</li>
<li><a href="architecture.html">Le dossier d'architecture</a>, aussi <a href="SPATIAL-architecture.pdf">en PDF</a>.</li>
</ul></section>
<section class="bande"><h2>Les bibliothèques</h2><ul class="feuilles">{li}</ul></section>
<section class="bande"><h2>De la licence à la recherche</h2><div class="niveaux">{par}</div></section>
<section class="bande"><h2>L'auteur</h2><p>Hicham Kebieche est enseignant-chercheur en sciences économiques, économétrie et méthodes quantitatives à l'Université Abderrahmane Mira de Béjaïa. SPATIAL prolonge ses bibliothèques de <a href="https://kebhic.github.io/mathematics/">mathématiques</a>, de <a href="https://kebhic.github.io/stat_proba/">statistique et probabilités</a>, d'<a href="https://kebhic.github.io/econometrics/">économétrie</a> et d'<a href="https://kebhic.github.io/optim/">optimisation</a>.</p></section>
"""))

# Catalogue
def fiche(c):
    v = V[c]; pre = " ; ".join(map(nom, v["prerequis"])) or "aucun"
    return f'<details class="vol" id="{c.lower()}"><summary><code>{c}</code><span class="t">{v["titre"]}</span><span>{niv(c)}</span><span class="etat {v["etat"]}">{ETATS[v["etat"]]}</span></summary><ol>' + "".join(f'<li><a href="{v["pages"][str(k)]}.html">{t}</a></li>' if str(k) in v["pages"] else f"<li>{t}</li>" for k, t in enumerate(v["chapitres"], 1)) + f"</ol>" + (f'<p><a href="{v["manuel"]}">Le manuel complet, en PDF</a>, première version en attente de relecture.</p>' if "manuel" in v else "") + f"<p>À lire avant : {pre}. Production : vague {v['vague']}.</p></details>"
s = ""
for b, x in B.items():
    s += f"\n## {x['titre']} {{#{b.lower()}}}\n\n*{x['question']}*" + (f" {x['renvoi']}" if "renvoi" in x else "") + "\n" + html("".join(map(fiche, de(b))))
ecrire("catalogue.qmd", s)
ecrire("eco.qmd", html("".join(map(fiche, de("ECO")))))

# Parcours
s = ""
for t, ns, d in ET:
    s += f"\n## {t}\n\n{d}\n\n| Volume | Niveaux | Chapitres | État |\n|:--|:--|--:|:--|\n"
    cs = [c for c, v in V.items() if set(v["niveaux"]) & set(ns)]
    for c in sorted(cs, key=lambda c: (list(N).index(V[c]["niveaux"][0]), V[c]["vague"])): s += f"| [{V[c]['titre']}](catalogue.qmd#{c.lower()}) | {niv(c)} | {len(V[c]['chapitres'])} | {ETATS[V[c]['etat']]} |\n"
ecrire("parcours.qmd", s)
def route(c): return "\n".join(f"{i}. " + (f"[{V[p]['titre']}](catalogue.qmd#{p.lower()})" if p in V else f"[{X[p]['titre']}]({X[p]['adresse']}), {X[p]['site']}") for i, p in enumerate(chemin(c), 1)) + "\n"
ecrire("route.qmd", route("ECO6"))

# Tableaux du dossier
s = "| N° | Bibliothèque | Volumes | Chapitres |\n|:--|:-------------------------|--:|--:|\n"
for b, x in B.items(): s += f"| {x['numero']} | {'**' + x['titre'] + '**' if b == 'ECO' else x['titre']} | {len(de(b))} | {chapitres(de(b))} |\n"
s += f"| | Total | {len(V)} | {chapitres(V)} |\n\n: Les douze bibliothèques {{#tbl-biblio}}\n"
ecrire("biblio.qmd", s)
s = "| Vague | Volumes, dans l'ordre du registre | Chapitres |\n|--:|:---------------------------------|--:|\n"
for k in range(1, 6):
    cs = [c for c in V if V[c]["vague"] == k]; s += f"| {k} | {', '.join(cs)} | {chapitres(cs)} |\n"
ecrire("vagues.qmd", s + "\n: Les vagues de production {#tbl-vagues}\n")
s = ""
for b, x in B.items():
    s += f"\n### {x['numero']} {x['titre']} {{.unnumbered .unlisted}}\n"
    for c in de(b): s += f"\n**{c}. {V[c]['titre']}** ({niv(c)} ; après {', '.join(V[c]['prerequis']) or 'rien'}). " + " · ".join(V[c]["chapitres"]).replace("(I − ρW)⁻¹", "$(I-\\rho W)^{-1}$").replace("I + ρW + ρ²W² + …", "$I+\\rho W+\\rho^2W^2+\\cdots$").replace("I − ρW", "$I-\\rho W$").replace(" ρ", " $\\rho$").replace("β", "$\\beta$") + ".\n"
ecrire("annexe.qmd", s)

# Programmes et sorties d'un chapitre
def code(c, k):
    d = R / "volumes" / c / "code"
    for ext, lg, sortie in (("py", "python", "python"), ("R", "r", "r")):
        f, s = d / f"{k:02}.{ext}", d / f"{k:02}-{sortie}.txt"
        ecrire(f"{c.lower()}-{k:02}-{ext.lower()}.qmd", f"```{{.{lg}}}\n{f.read_text(encoding='utf8').rstrip()}\n```\n\nSortie :\n\n```{{.default}}\n{s.read_text(encoding='utf8').rstrip()}\n```\n")
for c, k, p in LUS: code(c, k)

# Contrastes : calculés sur theme/site.css
css = (R / "theme/site.css").read_text(encoding="utf8")
def jetons(sel):
    return dict(re.findall(r"--([\w]+):(#[0-9A-Fa-f]{3,6})", re.search(re.escape(sel) + r"\{([^}]*)\}", css)[1]))
def lum(h):
    h = h[1:]; h = "".join(a * 2 for a in h) if len(h) == 3 else h
    f = lambda v: v / 12.92 if v <= .03928 else ((v + .055) / 1.055) ** 2.4
    a, b, c = (f(int(h[i:i+2], 16) / 255) for i in (0, 2, 4)); return .2126 * a + .7152 * b + .0722 * c
def rap(a, b): x, y = sorted((lum(a), lum(b)), reverse=True); return (x + .05) / (y + .05)
clair = jetons("body"); sombre = {**clair, **jetons("body.quarto-dark")}
PA = [("encre", "fond", 4.5, "Texte"), ("encre2", "fond", 4.5, "Texte secondaire"), ("encre", "plan", 4.5, "Texte sur bandeau"), ("lien", "fond", 4.5, "Liens"), ("lien", "mer", 4.5, "Nom de la mer"), ("encre", "terre", 4.5, "Titre sur la carte"), ("encre", "mer", 4.5, "Titre sur la mer"), ("choc", "fond", 3, "Origine du choc"), ("bord", "fond", 3, "Contour des commandes")]
s = "| Usage | Couleurs, mode clair | Clair | Sombre | Seuil |\n|:------------|:----------------|--:|--:|--:|\n"; bas = []
for a, b, m, u in PA:
    x, y = rap(clair[a], clair[b]), rap(sombre[a], sombre[b]); s += f"| {u} | `{clair[a]}` sur `{clair[b]}` | {x:.1f} | {y:.1f} | {m} |\n".replace(".", ",")
    if min(x, y) < m: bas.append(f"{u} : {x:.2f} / {y:.2f}")
if bas: sys.exit("Contraste insuffisant : " + " ; ".join(bas))
ecrire("contrastes.qmd", s + "\n: Contrastes mesurés à chaque construction {#tbl-contrastes}\n")

# Bibliographie, par rubrique
bib = (R / "bibliographie/references.bib").read_text(encoding="utf8"); s = ""
RU = {"fondateurs": "Textes fondateurs", "manuels": "Manuels de référence", "methodes": "Méthodes", "debats": "Débats et mises au point", "economie": "Économie et territoire", "outils": "Logiciels et données"}
E = re.findall(r"@\w+\{(\w+),(.*?)\n\}", bib, re.S)
for g, t in RU.items():
    cs = [k for k, c in E if f"keywords = {{{g}}}" in c]
    s += f"\n## {t}\n\n" + "".join(f"::: {{.ref-ligne}}\n@@{k}@@\n:::\n\n" for k in cs)
def apa(k):
    c = dict(E)[k]; f = dict(re.findall(r"  (\w+) = \{(.*)\}", c)); f = {a: b.strip("{}").replace("--", "–").replace("\\&", "&") for a, b in f.items()}
    au = [(n.split(", ")[0], "".join(p[0] + ". " for p in re.split(r"[ .\-]+", (n.split(", ") + [""])[1]) if p).strip()) for n in f["author"].split(" and ")]
    au = [f"{a}, {b}" if b else a for a, b in au]; au = au[0] if len(au) == 1 else ", ".join(au[:-1]) + " et " + au[-1] if len(au) < 8 else ", ".join(au[:3]) + " et al."
    if "journal" in f:
        q = f"{f['title']}. *{f['journal']}*" + (f", *{f['volume']}*" if "volume" in f else "") + (f"({f['number']})" if "number" in f else "") + (f", {f['pages']}" if "pages" in f else "")
    else: q = f"*{f['title']}*. {f['publisher']}"
    return f"{au} ({f['year']}). {q}. <{'https://doi.org/' + f['doi'] if 'doi' in f else f['url']}>".replace(". . ", ". ").replace("?.", "?").replace("?*. ", "?* ")
ecrire("bibliographie.qmd", re.sub(r"@@(\w+)@@", lambda m: apa(m[1]), s))
(R / "_variables.yml").write_text(f"""chiffres: "{len(B)} bibliothèques, {len(V)} volumes et {chapitres(V)} chapitres"\nnref: "{len(E)}"\nautres: "{chapitres(V) - 1}"\n""", encoding="utf8")
print(f"Registre correct : {len(V)} volumes, {chapitres(V)} chapitres, {len(E)} références.")
