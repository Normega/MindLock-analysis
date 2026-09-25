#!/usr/bin/env bash
# build_complete.sh — circulation copies of the manuscript and supplement as Word files, with
# figures embedded where they are first cited and a reference list assembled from
# repo/Docs/References_MP.md. Not the submission layout (see build_docs.sh mp for that).
#
#   bash code/build_complete.sh
#
# Outputs: repo/Docs/MindLock_Manuscript_complete.docx, repo/Docs/MindLock_Supplement_complete.docx
set -euo pipefail
SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$SCRIPTDIR/.." && pwd)"
D="$ROOT/repo/Docs"
python3 "$SCRIPTDIR/build_complete.py" "$D"
for base in MindLock_Manuscript_complete MindLock_Supplement_complete; do
  ( cd "$D" && pandoc "$base.md" \
      --reference-doc=apa-reference.docx \
      --from=markdown+pipe_tables+tex_math_dollars+raw_tex+raw_attribute+bracketed_spans+fenced_divs+superscript+subscript \
      --resource-path=.:"$ROOT" \
      -o "$base.docx" )
  ls -la "$D/$base.docx"
done
