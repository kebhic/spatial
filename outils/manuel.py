"""Assemble les chapitres d'un volume en un manuel PDF : telechargements/ECO2.pdf.   python outils/manuel.py ECO2
   Les chapitres du site restent la seule source. Les corrigés et les programmes passent en annexe. Demande LuaLaTeX."""
import re, shutil, subprocess, sys
from registre import R, V
c = sys.argv[1]; v = V[c]; S = R / "volumes" / c; M = R / "_manuel" / c; site = "https://kebhic.github.io/spatial/"
if len(v["pages"]) != len(v["chapitres"]): sys.exit(f"{c} : il manque des chapitres")
shutil.rmtree(M, ignore_errors=True); (M / "images").mkdir(parents=True)

FICHE = (S / "diaporamas/fiche.qmd").is_file()

def blocs(t):
    """Retire les blocs réservés au HTML, garde le contenu de ceux du PDF."""
    o, pile, code = [], [], False
    for l in t.split("\n"):
        if l.startswith("```"): code = not code
        m = None if code else re.match(r"^:::+\s*(.*)$", l)
        if m and m[1]:
            pile.append("html" if 'when-format="html"' in m[1] else "pdf" if 'when-format="pdf"' in m[1] else "autre"); garde = pile[-1] == "autre"
        elif m: garde = pile.pop() == "autre"
        else: garde = True
        if garde and "html" not in pile: o.append(l)
    if pile: sys.exit("bloc non fermé")
    return "\n".join(o)

def renvois(t, k):
    """Rend les identifiants uniques, et numérote sections et exercices par chapitre."""
    t = re.sub(r"\]\((\d\d)-[\w-]+\.qmd#(def|prp|fig|tbl)-([\w-]+)\)", lambda m: f"](§{m[2]}-c{int(m[1])}-{m[3]})", t)          # vers un énoncé d'un autre chapitre
    t = re.sub(r"(#|@)(def|prp|fig|tbl)-", rf"\1\2-c{k}-", t).replace("](§", "](#")
    t = re.sub(r"chapitre (\d+), exercice (\d)", r"exercice \1.\2", t)
    t = re.sub(r"chapitre (\d+) \(exercice (\d)\)", r"chapitre \1 (exercice \1.\2)", t)
    t = re.sub(r"([Ee]xercice) (\d)(?!\.?\d)", rf"\1 {k}.\2", t)
    t = re.sub(r"\b(section) (\d)(?!\.?\d)", rf"\1 {k}.\2", t)
    t = re.sub(r"\]\((\d\d)-[\w-]+\.qmd\)", lambda m: f"](#sec-c{int(m[1])})", t)
    if FICHE: t = t.replace(f"](../../telechargements/{c}-fiche.pdf)", "](#sec-fiche)")
    t = re.sub(r"\]\(\.\./\.\./([\w/-]+)\.qmd\)", rf"]({site}\1.html)", t)
    return re.sub(r"\]\(\.\./(\w+)/([\w-]+)\.qmd\)", rf"]({site}volumes/\1/\2.html)", t)          # vers un autre volume : le site

corr, prog, noms = [], [], []
for n, (k, p) in enumerate(sorted(v["pages"].items(), key=lambda x: int(x[0]))):
    k = int(k); f = R / f"{p}.qmd"; t = f.read_text(encoding="utf8"); _, y, t = t.split("---\n", 2); titre = re.search(r'^title: "(.*)"', y, re.M)[1]
    x = (S / f"exercices/_{k:02}.qmd").read_text(encoding="utf8"); x = x[:re.search(r"^(### |\*\*)Vérifier les corrigés", x, re.M).start()]
    sol = re.compile(r'^::: \{\.callout-tip[^}]*title="Corrigé de l\'exercice (\d)"\}\n(.*?)\n:::[ ]*$', re.M | re.S); s = sol.findall(x)
    if [int(a) for a, _ in s] != list(range(1, len(s) + 1)): sys.exit(f"chapitre {k} : corrigés mal lus")
    x = re.sub(r"\n{3,}", "\n\n", sol.sub("", x)); assert "callout" not in x
    corr.append(f"```{{=latex}}\n\\needspace{{14\\baselineskip}}\n```\n\n## {titre} {{#sec-corr-{k}}}\n\n" + "\n\n".join(renvois(f"**Exercice {a}.** {b.strip()}" if not b.lstrip().startswith(("(", "|", "$$", "* ", "- ", "!")) else f"```{{=latex}}\n\\needspace{{9\\baselineskip}}\n```\n\n**Exercice {a}.**\n\n{b.strip()}", k) for a, b in s))
    t = re.sub(r"\{\{< include exercices/_\d+\.qmd >\}\}", lambda _: x + f"\nLes corrigés sont dans l'[annexe A](#sec-corr-{k}).", t)
    def panneau(m):
        g = [(R / "_gen" / a).read_text(encoding="utf8") for a in re.findall(r"_gen/([\w-]+\.qmd)", m[0])]; assert len(g) == 2
        prog.append(f"## {titre} {{#sec-prog-{k}}}\n\n### Python {{.unnumbered}}\n\n{g[0]}\n\n### R {{.unnumbered}}\n\n{g[1]}"); return f"Les deux programmes, en Python et en R, sont dans l'[annexe B](#sec-prog-{k})."
    t, a = re.subn(r"^::: \{\.panel-tabset\}.*?^:::$", panneau, t, flags=re.M | re.S); assert a == 1, k
    t = t[:t.index("## Références {.unnumbered}")]; t = re.sub(r"\n\*\*État\.\*\*.*\n", "\n", t)
    t = renvois(blocs(t), k)
    for i in set(re.findall(r"\.\./\.\./images/([\w-]+\.pdf)", t)): shutil.copy(R / "images" / i, M / "images" / i)
    t = t.replace("../../images/", "images/")
    if re.search(r"\]\((\.\./|\d\d-)", t): sys.exit(f"chapitre {k} : lien relatif oublié")
    t = re.sub(r"(?<=\n\n)((?:#+ .*\n\n)*)((?:\|.*\n)+)", lambda m: f"```{{=latex}}\n\\needspace{{{min(34, int(m[2].count(chr(10)) * 1.35) + 4 + 2 * m[1].count('#'))}\\baselineskip}}\n```\n\n{m[1]}{m[2]}", t)          # un tableau ne se coupe pas
    noms.append(f"chapitre-{k}.qmd"); (M / noms[-1]).write_text(f"# {titre} {{#sec-c{k}}}\n\n```{{=latex}}\n{{\\noindent\\small\\itshape En ligne : \\url{{{site}{p}.html}}\\par}}\n```\n{t}", encoding="utf8")

lire = lambda n: (S / "manuel" / f"{n}.md").read_text(encoding="utf8")
(M / "index.qmd").write_text(lire("avant-propos"), encoding="utf8"); (M / "notations.qmd").write_text(lire("notations"), encoding="utf8"); (M / "donnees.qmd").write_text(lire("donnees"), encoding="utf8")
(M / "corriges.qmd").write_text("# Corrigés des exercices {#sec-corriges}\n\nLes nombres de ces corrigés sont recalculés par les programmes `volumes/" + c + "/code/*-exercices.py` du dépôt.\n\n" + "\n\n".join(corr), encoding="utf8")
(M / "programmes.qmd").write_text("# Programmes {#sec-programmes}\n\nLes programmes se lancent depuis la racine du dépôt <https://github.com/kebhic/spatial>. Chacun est suivi de ce qu'il affiche.\n\n" + "\n\n".join(prog), encoding="utf8")
(M / "bibliographie.qmd").write_text("# Bibliographie {.unnumbered}\n\n::: {#refs}\n:::\n", encoding="utf8")
if FICHE:          # la fiche d'une page devient la dernière annexe
    shutil.copy(R / "telechargements" / f"{c}-fiche.pdf", M / "images/fiche.pdf")
    (M / "fiche.qmd").write_text(lire("fiche") + "\n```{=latex}\n\\includepdf[pagecommand={\\thispagestyle{empty}}]{images/fiche.pdf}\n```\n", encoding="utf8")
subprocess.run([sys.executable, str(R / "outils/couverture.py"), c], check=True); shutil.copy(R / "images" / f"couverture-{c.lower()}.pdf", M / "images/couverture.pdf")
for a, b in (("theme/pdf.tex", "pdf.tex"), ("theme/manuel.tex", "manuel.tex"), ("theme/apa.csl", "apa.csl"), ("bibliographie/references.bib", "references.bib")): shutil.copy(R / a, M / b)
(M / "titre.tex").write_text((R / "theme/manuel-titre.tex").read_text(encoding="utf8").replace("@TITRE@", v["titre"]), encoding="utf8")
(M / "_quarto.yml").write_text(f"""project: {{type: book, output-dir: _livre}}
lang: fr
book:
  title: "{v['titre']}"
  author: "Hicham Kebieche"
  output-file: "{c}"
  chapters: [index.qmd, notations.qmd, {", ".join(noms)}, bibliographie.qmd]
  appendices: [corriges.qmd, programmes.qmd, donnees.qmd{", fiche.qmd" if FICHE else ""}]
bibliography: references.bib
csl: apa.csl
format:
  pdf:
    pdf-engine: lualatex
    documentclass: scrbook
    classoption: [twoside, open=right, numbers=noenddot]
    papersize: a4
    fontsize: 11pt
    toc: true
    toc-depth: 2
    number-sections: true
    number-depth: 2
    colorlinks: true
    linkcolor: MidnightBlue
    urlcolor: MidnightBlue
    citecolor: black
    callout-icon: false
    fig-pos: H
    include-in-header: [pdf.tex, manuel.tex]
    include-before-body: titre.tex
""", encoding="utf8")
q = shutil.which("quarto") or sys.exit("Quarto est introuvable.")
subprocess.run([q, "render", "--to", "pdf"], cwd=M, check=True)
d = R / "telechargements" / f"{c}.pdf"; shutil.copy(M / "_livre" / f"{c}.pdf", d); print(d.relative_to(R), f"{d.stat().st_size / 1e6:.1f} Mo")
