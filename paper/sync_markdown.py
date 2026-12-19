#!/usr/bin/env python3
"""Regenerate the Markdown reading edition from the authoritative LaTeX source."""
from pathlib import Path
import subprocess
import re
import yaml

directory = Path(__file__).resolve().parent
result = subprocess.check_output([
    "pandoc", "manuscript.tex", "--from=latex",
    "--to=markdown-citations-simple_tables-multiline_tables-grid_tables+pipe_tables+tex_math_dollars",
    "--wrap=none", "--standalone", "--bibliography=references.bib", "--citeproc",
    "--metadata=reference-section-title:References",
], cwd=directory, encoding="utf-8")
metadata, body = result.split("\n---\n", 1)
meta = yaml.safe_load(metadata[4:])
author = meta["author"]
if isinstance(author, list):
    author = "; ".join(str(a) for a in author)
abstract = meta.get("abstract", "")
body = re.sub(r"\[([^\[\]\n]+)\]\{\.nocase\}", r"\1", body)
body = re.sub(r"(figures/[^)\s]+)\.pdf", r"\1.png", body)
# Pandoc represents longtable's repeat head as an extra first data row.
lines = body.splitlines()
clean = []
for i, line in enumerate(lines):
    if i >= 2 and line.startswith("|") and line == lines[i-2] and re.match(r"^\|[ :|\-]+\|$", lines[i-1]):
        continue
    clean.append(line)
body = "\n".join(clean) + "\n"
body = re.sub(r"(?m)^(#+) ", r"\1# ", body)
body = re.sub(r"\{reference-type=\"ref\" reference=\"[^\"]+\"\}", "", body)
body = re.sub(r'\{#fig:[^}]+\}', '', body)
# Prefer LaTeX numbering. Pandoc otherwise assigns different counters.
aux = directory / "manuscript.aux"
if not aux.exists():
    raise SystemExit("Build manuscript.tex with LaTeX first to resolve cross-references.")
labels = dict(re.findall(r"\\newlabel\{([^}]+)\}\{\{([^}]+)\}", aux.read_text(encoding="utf-8")))
body = re.sub(r"\[([0-9.]+)\]\(#([^)]*)\)", lambda m: f"[{labels.get(m[2], m[1])}](#{m[2]})", body)

# Turn Pandoc's fenced divs into anchors, retaining ordinary Markdown tables.
def render_block(match):
    key, content = match.groups()
    number = labels.get(key)
    if number and key.startswith("tab:"):
        content = content.replace("\n: ", f"\n**Table {number}.** ")
    if number and key.startswith(("thm:", "prop:")):
        content = re.sub(r"^(\*\*(?:Theorem|Proposition) )[\d.]+", lambda m: m[1] + number, content)
    return f'<a id="{key}"></a>\n\n{content}'

body = re.sub(r"^::: \{#((?:thm|prop|tab):[\w-]+)[^}]*\}\n(.*?)\n:::$",
              render_block, body, flags=re.M | re.S)
body = re.sub(r"^:{3,}.*\n", "", body, flags=re.M)
body = re.sub(r"(?m)^(#+ .+?) \{#(sec:[^}]+)\}$", r'<a id="\2"></a>' + "\n\n" + r"\1", body)
body = re.sub(r"(?m)^(#+ .+?) \{#[^}]+\}$", r"\1", body)
body = re.sub(r"(?m)^(\d+\. +)\*\*([^*]+:)\* (.+)\*$", r"\1**\2** \3", body)
body = re.sub(r'<figure id="([^"]+)"[^>]*>\s*<embed src="([^"]+)" />\s*'
              r'<figcaption>(.*?)</figcaption>\s*</figure>',
              lambda m: f'<a id="{m[1]}"></a>\n\n![{m[3]}]({m[2]})\n\n{m[3]}', body, flags=re.S)
# Recent Pandoc versions put the ID on the caption instead of a fenced div.
def render_table(match):
    table, caption, key = match.groups()
    return f'<a id="{key}"></a>\n\n**Table {labels[key]}.** {caption}\n\n{table}'


body = re.sub(r"^((?:\|[^\n]*\n)+)\n: (.*?) \{#(tab:[\w-]+)\}$",
              render_table, body, flags=re.M)
anchors = set(re.findall(r'<a id="([^"]+)"></a>', body))
missing = (set(re.findall(r"\]\(#([^)]+)\)", body)) |
           {key for key in labels if key.startswith("tab:")}) - anchors
if missing:
    raise ValueError(f"Unresolved Markdown anchors: {sorted(missing)}")
body = re.sub(r"\n{3,}", "\n\n", body)
title = re.sub(r"\\?\s*\n\s*", " ", str(meta["title"])).strip()
out = "# " + title + "\n\n" + str(author) + "\n\n" + str(meta["date"]) + "\n\n## Abstract\n\n" + str(abstract).strip() + "\n\n" + body.lstrip()
(directory / "manuscript.md").write_text(out, encoding="utf-8", newline="\n")
