"""Insert (or re-insert) all registered figures into the chapter files.

Each figure is placed at the end of the section whose heading equals its
`anchor`, i.e. just before the next heading outside any ::: callout block.
Running the script again first removes previously inserted figures, so it is
safe to re-run after editing captions in the figure scripts.
"""
import json
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "apparatus"))
from latexfix import fix  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
BOOK = os.path.normpath(os.path.join(HERE, "..", ".."))
figs = json.load(open(os.path.join(HERE, "..", "figures.json")))

by_chapter = {}
for f in figs:
    by_chapter.setdefault(f["chapter"], []).append(f)

for chapter, items in by_chapter.items():
    path = os.path.join(BOOK, "chapters", chapter)
    lines = open(path).read().split("\n")
    # remove previous insertions
    lines = [l for l in lines if not (l.startswith("![") and "../figures/" in l)]
    cleaned = []
    for l in lines:  # collapse runs of blank lines left behind
        if l.strip() == "" and cleaned and cleaned[-1].strip() == "" :
            continue
        cleaned.append(l)
    lines = cleaned

    def heading_positions():
        pos, depth = [], 0
        for i, l in enumerate(lines):
            if l.startswith(":::"):
                depth = depth + 1 if l.strip() != ":::" else max(depth - 1, 0)
                continue
            if depth == 0 and l.startswith("#"):
                pos.append(i)
        return pos

    for item in items:
        heads = heading_positions()
        try:
            i = next(h for h in heads if lines[h].strip() == item["anchor"].strip())
        except StopIteration:
            raise SystemExit(f"Anchor not found in {chapter}: {item['anchor']}")
        nxt = next((h for h in heads if h > i), len(lines))
        # keep figures already inserted for this section in order
        label = "fig-" + re.sub(r"[^a-z0-9-]", "-", item["name"].lower())
        block = ["", f"![{fix(item['caption'])}](../figures/{item['name']}){{#{label} width=85%}}", ""]
        while nxt > 0 and lines[nxt - 1].strip() == "":
            nxt -= 1
        lines[nxt:nxt] = block
    text = "\n".join(lines)
    text = re.sub(r"\n{3,}", "\n\n", text)
    open(path, "w").write(text)
    print(f"{chapter}: {len(items)} figures")
