#!/usr/bin/env bash
# build_review_copy.sh — a READING copy of the MP draft with figures embedded.
#
# WHY THIS IS SEPARATE. Molecular Psychiatry requires that "Figures should not be
# embedded within the text" and that legends appear on their own page after the
# references. MindLock_MP.md is built to that rule, which makes it correct to submit and
# awkward to read. This produces MindLock_MP_review.docx, identical in text but with each
# figure placed under its legend, for circulation and comment only. Never submit it.
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
. "$SCRIPTDIR/config.sh"
D="$MINDLOCK_ROOT/repo/Docs"
python3 - "$D" <<'PY'
import io, re, sys
D = sys.argv[1]
s = io.open(f"{D}/MindLock_MP.md", encoding="utf-8").read()
figs = {1: "Figure1_behavioural.png", 2: "Figure3_H2_A.png",
        3: "Figure2_maineffects.png", 4: "Figure4_coupling.png"}
# Insert each image immediately after its legend paragraph.
done = 0
for n, f in figs.items():
    # \n\n OR end-of-string: the last legend has no trailing blank line.
    m = re.search(rf"(\*\*Figure {n}\..*?)(\n\n|\s*$)", s, re.S)
    if not m:
        print(f"  WARNING: no legend found for Figure {n}"); continue
    s = s[:m.end(1)] + f"\n\n![](../../figures/{f}){{width=6.5in}}\n" + s[m.end(1):]
    done += 1
s = s.replace('title: "', 'title: "REVIEW COPY (figures embedded, do not submit) — ', 1)
io.open(f"{D}/MindLock_MP_review.md", "w", encoding="utf-8").write(s)
print(f"  wrote MindLock_MP_review.md with {done} of {len(figs)} figures embedded")
PY
( cd "$D" && pandoc MindLock_MP_review.md --reference-doc=apa-reference.docx \
    --from=markdown+pipe_tables+tex_math_dollars+raw_tex+bracketed_spans+superscript+subscript \
    --resource-path=.:"$MINDLOCK_ROOT" -o MindLock_MP_review.docx )
ls -la "$D/MindLock_MP_review.docx"
