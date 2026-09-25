#!/usr/bin/env python3
"""build_complete.py — assemble reading-complete manuscript and supplement Markdown.

Writes repo/Docs/MindLock_Manuscript_complete.md and MindLock_Supplement_complete.md, which
build_complete.sh renders to .docx. The sources (MindLock_MP.md, MindLock_Supplementary.md)
are never modified.

Manuscript: title page; Table 1 placed after the paragraph that first cites it; each figure
placed, with its legend, after the paragraph that first cites it; a reference list assembled
from the verified entries in References_MP.md. Every in-text citation must resolve to an entry
or to an explicit QUERY below, otherwise the build stops.

Supplement: each supplementary figure is moved from the figures section to the end of the
section its caption points to ("See Sx.").

This is a circulation copy. Molecular Psychiatry wants figures as separate files and legends
after the references, which is how MindLock_MP.md is laid out for submission.
"""
import re, sys
from pathlib import Path

D = Path(sys.argv[1] if len(sys.argv) > 1 else "repo/Docs")
PAGEBREAK = '```{=openxml}\n<w:p><w:r><w:br w:type="page"/></w:r></w:p>\n```'

FIGURES = {1: "Figure1_behavioural.png", 2: "Figure3_H2_A.png", 3: "Figure2_maineffects.png",
           4: "Figure4_coupling.png"}

# Works cited in the text whose record sits in the prose sections of References_MP.md rather
# than its verified tables. Each was re-verified against CrossRef on 2026-09-13 (Sheline 2010 and
# Brewer 2011 retrieved from CrossRef on 2026-09-24; Nock 2018, Teasdale 1988 and the
# Cochrane Hawton 2016 on 2026-09-25, the last choice made in B. Gjelsvik's 18 Sept review).
EXTRA = {
 ("barnard", 2, "1991"): "Barnard, P. J., & Teasdale, J. D. (1991). Interacting cognitive subsystems: A systemic approach to cognitive-affective interaction and change. *Cognition and Emotion, 5*(1), 1–39. https://doi.org/10.1080/02699939108411021",
 ("coppersmith", 3, "2022"): "Coppersmith, D. D. L., Fortgang, R. G., Kleiman, E. M., Millner, A. J., Yeager, A. L., Mair, P., & Nock, M. K. (2022). Effect of frequent assessment of suicidal thinking on its incidence and severity: High-resolution real-time monitoring study. *The British Journal of Psychiatry, 220*(1), 41–43. https://doi.org/10.1192/bjp.2021.97",
 ("van bentum", 3, "2023"): "van Bentum, J. S., Kerkhof, A. J. F. M., Huibers, M. J. H., Holmes, E. A., de Geus, S., & Sijbrandij, M. (2023). The Suicidal Intrusions Attributes Scale (SINAS): A new tool measuring suicidal intrusions. *Frontiers in Psychiatry, 14*, 1158340. https://doi.org/10.3389/fpsyt.2023.1158340",
 ("farb", 3, "2007"): "Farb, N. A. S., Segal, Z. V., Mayberg, H., Bean, J., McKeon, D., Fatima, Z., & Anderson, A. K. (2007). Attending to the present: Mindfulness meditation reveals distinct neural modes of self-reference. *Social Cognitive and Affective Neuroscience, 2*(4), 313–322. https://doi.org/10.1093/scan/nsm030",
 ("kaplow", 3, "2014"): "Kaplow, J. B., Gipson, P. Y., Horwitz, A. G., Burch, B. N., & King, C. A. (2014). Emotional suppression mediates the relation between adverse life events and adolescent suicide: Implications for prevention. *Prevention Science, 15*(2), 177–185. https://doi.org/10.1007/s11121-013-0367-9",
 ("gjelsvik", 3, "2018"): "Gjelsvik, B., Lovric, D., & Williams, J. M. G. (2018). Embodied cognition and emotional disorders. *Journal of Experimental Psychopathology, 9*(3), pr.035714. https://doi.org/10.5127/pr.035714",
 ("hawton", 3, "2016"): "Hawton, K., Witt, K. G., Taylor Salisbury, T. L., Arensman, E., Gunnell, D., Hazell, P., Townsend, E., & van Heeringen, K. (2016). Psychosocial interventions for self-harm in adults. *Cochrane Database of Systematic Reviews*, 2016(5), CD012189. https://doi.org/10.1002/14651858.CD012189",
 ("sheline", 3, "2010"): "Sheline, Y. I., Price, J. L., Yan, Z., & Mintun, M. A. (2010). Resting-state functional MRI in depression unmasks increased connectivity between networks via the dorsal nexus. *Proceedings of the National Academy of Sciences, 107*(24), 11020–11025. https://doi.org/10.1073/pnas.1000446107",
 ("brewer", 3, "2011"): "Brewer, J. A., Worhunsky, P. D., Gray, J. R., Tang, Y.-Y., Weber, J., & Kober, H. (2011). Meditation experience is associated with differences in default mode network activity and connectivity. *Proceedings of the National Academy of Sciences, 108*(50), 20254–20259. https://doi.org/10.1073/pnas.1112029108",
 ("nock", 3, "2018"): "Nock, M. K., Han, G., Millner, A. J., Gutierrez, P. M., Joiner, T. E., Hwang, I., King, A., Naifeh, J. A., Sampson, N. A., Zaslavsky, A. M., Stein, M. B., Ursano, R. J., & Kessler, R. C. (2018). Patterns and predictors of persistence of suicide ideation: Results from the Army Study to Assess Risk and Resilience in Servicemembers (Army STARRS). *Journal of Abnormal Psychology, 127*(7), 650–658. https://doi.org/10.1037/abn0000379",
 ("teasdale", 1, "1988"): "Teasdale, J. D. (1988). Cognitive vulnerability to persistent depression. *Cognition and Emotion, 2*(3), 247–274. https://doi.org/10.1080/02699938808410927",
}

SURN = r"(?:van |de |van der )?[A-Z][A-Za-z'’\-]+"

def authors(s):
    s = s.replace(" et al.", ",ETAL").replace("&", ",")
    return [p.strip() for p in s.split(",") if p.strip()]

def key(auth, year):
    names = [a for a in auth if a != "ETAL"]
    return (names[0].lower(), 3 if ("ETAL" in auth or len(names) >= 3) else len(names), year)

def citations(body):
    b = " ".join(body.split()); keys = {}
    for g in re.findall(r"\(([^()]*\d{4}[a-z]?)\)", b):
        for c in g.split(";"):
            m = re.match(rf"\s*(?:e\.g\.,\s*)?({SURN}.*?)\s*,\s*(\d{{4}}[a-z]?)\s*$", c)
            if m: keys.setdefault(key(authors(m.group(1)), m.group(2)), c.strip())
    for m in re.finditer(rf"({SURN}(?: et al\.| (?:&|and) {SURN})?) \((\d{{4}}[a-z]?)\)", b):
        keys.setdefault(key(authors(m.group(1).replace(" and ", " & ")), m.group(2)), m.group(0))
    return keys

def verified_entries():
    t = (D / "References_MP.md").read_text(encoding="utf-8"); E = {}
    for cited, ref, doi in re.findall(r"(?m)^\| ([^|]+?) \| ([^|]+?\(\d{4}[a-z]?\)[^|]*?) \| (10\.[^|]+?) \|", t):
        m = re.match(r"(.*),\s*(\d{4}[a-z]?)$", cited.strip())
        if m: E[key(authors(m.group(1)), m.group(2))] = f"{ref.strip()} https://doi.org/{doi.strip()}"
    return E

def body_words(t):
    t = re.sub(r"<!--.*?-->", "", t, flags=re.S); t = re.sub(r"`\[.*?\]`", "", t, flags=re.S)
    n = 0
    for s in re.split(r"^# ", t, flags=re.M):
        if s.split("\n", 1)[0].strip() in ("Introduction", "Materials and Methods", "Results", "Discussion"):
            n += len(re.sub(r"[*`#\\]|newpage", "", s.split("\n", 1)[1]).split())
    return n

def paragraph_end_after(t, pattern, start):
    m = re.search(pattern, t[start:])
    if not m: return None
    pos = start + m.end(); nxt = t.find("\n\n", pos)
    return len(t) if nxt < 0 else nxt

def manuscript():
    src = (D / "MindLock_MP.md").read_text(encoding="utf-8")
    title = re.search(r'^title: "(.*)"$', src, flags=re.M).group(1)
    words = body_words(src)
    t = re.sub(r"<!--.*?-->\n?", "", src, flags=re.S)
    t = re.sub(r"(?m)^\\newpage\s*$", PAGEBREAK, t)
    # cut the end matter off; its pieces are re-placed below
    i_tab = t.index("# Table 1"); i_leg = t.index("# Figure legends")
    tabblock = t[i_tab:i_leg]; legends = t[i_leg:].strip()
    t = t[:i_tab].rstrip()
    t = re.sub(r"\n```\{=openxml\}[^`]*```\s*$", "", t)   # trailing page break
    tables = {}
    for m in re.finditer(r"(?ms)^# Table (\d+)\n(.*?)(?=^# Table |\Z)", tabblock):
        body = re.sub(r"\n```\{=openxml\}[^`]*```", "", m.group(2)).strip()
        tables[int(m.group(1))] = f"**Table {m.group(1)}**\n\n{body}"
    legend = {}
    for n in FIGURES:
        m = re.search(rf"(\*\*Figure {n}\..*?)(?=\n\n\*\*Figure |\s*$)", legends, flags=re.S)
        assert m, f"no legend for Figure {n}"; legend[n] = m.group(1).strip()
    body_start = t.index("# Introduction")
    # tables and figures, each after the paragraph that first cites it (last to first)
    places = []
    for n in tables:
        pos = paragraph_end_after(t, rf"Table {n}(?![0-9])", body_start)
        assert pos, f"Table {n} not cited in the body"; places.append((pos, -n))
    for n in FIGURES:
        pos = paragraph_end_after(t, rf"Figure {n}(?![0-9])", body_start)
        assert pos, f"Figure {n} not cited in the body"; places.append((pos, n))
    for pos, n in sorted(places, reverse=True):
        block = (f"\n\n{tables[-n]}\n" if n < 0 else
                 f"\n\n![](../../figures/{FIGURES[n]}){{width=6.5in}}\n\n{legend[n]}\n")
        t = t[:pos] + block + t[pos:]
    # references
    cites = citations(src[src.index("# Introduction"):src.index("# Table 1")])
    E = verified_entries(); E.update({k: v for k, v in EXTRA.items() if k not in E})
    missing = sorted(c for k, c in cites.items() if k not in E)
    if missing: sys.exit(f"UNRESOLVED CITATIONS: {missing}")
    refs = sorted({E[k] for k in cites}, key=lambda r: re.sub(r"[^a-z ]", "", r.lower()))
    t += "\n\n" + PAGEBREAK + "\n\n# References\n\n::: {custom-style=\"Bibliography\"}\n" + "\n\n".join(refs) + "\n:::\n"
    # title page
    head = t[:t.index("# Abstract")]
    front = (head.rstrip() + "\n\n"
             "**Running title:** Cognitive mode and suicidal imagery\n\n"
             "`[AUTHORS, AFFILIATIONS AND CORRESPONDING AUTHOR]`\n\n"
             f"**Word count:** {words:,} ".replace(",", " ") + f"(Introduction, Methods, Results and Discussion); "
             f"{len(refs)} references; {len(tables)} tables and {len(FIGURES)} figures.\n\n" + PAGEBREAK + "\n\n")
    t = front + t[t.index("# Abstract"):]
    (D / "MindLock_Manuscript_complete.md").write_text(t, encoding="utf-8")
    return words, len(refs), len(cites), len(tables)

def supplement():
    t = (D / "MindLock_Supplementary.md").read_text(encoding="utf-8")
    t = re.sub(r"(?m)^\\newpage\s*$", PAGEBREAK, t)
    i = t.index("## S17. "); j = t.index("\nNot embedded", i)
    figblock = t[i:j]
    caps = re.findall(r"(?m)^!\[\*\*Figure S\d+\..*$", figblock)
    t = t[:i] + t[i:j].split("\n", 1)[0] + "\n\nThe figures are placed in the sections they support. " + t[j:]
    moved = 0
    for cap in caps:
        sec = re.search(r"See (S\d+)\.\]", cap).group(1)
        h = t.index(f"\n## {sec}. "); nxt = t.find("\n## ", h + 1)
        end = t.rfind("\n---", h, nxt) if t.rfind("\n---", h, nxt) > 0 else nxt
        t = t[:end].rstrip() + "\n\n" + cap + "\n" + t[end:]; moved += 1
    (D / "MindLock_Supplement_complete.md").write_text(t, encoding="utf-8")
    return moved

if __name__ == "__main__":
    w, nref, ncite, ntab = manuscript()
    print(f"  manuscript: {w} body words, {ncite} distinct citations -> {nref} references, "
          f"{len(FIGURES)} figures, {ntab} tables placed")
    print(f"  supplement: {supplement()} figures placed in their sections")
