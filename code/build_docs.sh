#!/usr/bin/env bash
# build_docs.sh — render the manuscript Markdown to Word.
#
#   bash code/build_docs.sh            # both documents
#   bash code/build_docs.sh main       # main text only
#   bash code/build_docs.sh supp       # supplement only
#
# The .docx files are CANONICAL for circulation but are NOT versioned (.gitignore has
# repo/Docs/MindLock_*.docx) — the Markdown is the source of truth. Rebuild after any edit.
#
# apa-reference.docx carries Times New Roman 12 pt double-spaced. Note that pandoc takes the
# body font from the reference doc's theme1.xml, NOT only from styles.xml — both were patched.
# Do not regenerate that file with `pandoc --print-default-data-file`; the patch would be lost.
#
# Resolved-image paths: figure links in the Markdown are written ../../figures/... relative to
# repo/Docs, so pandoc must run from that directory.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
D="$ROOT/repo/Docs"

what="both"
publish=0
for arg in "$@"; do
  case "$arg" in
    --publish) publish=1 ;;
    main|supp|mp|both|all) what="$arg" ;;
    *) echo "usage: build_docs.sh [main|supp|mp|both|all] [--publish]" >&2; exit 2 ;;
  esac
done

render() {
  local base="$1"
  echo "== $base.md -> $base.docx"
  ( cd "$D" && pandoc "$base.md" \
      --reference-doc=apa-reference.docx \
      --from=markdown+pipe_tables+tex_math_dollars+raw_tex+bracketed_spans+superscript+subscript \
      --resource-path=.:"$ROOT" \
      -o "$base.docx" )
  ls -la "$D/$base.docx"
}

case "$what" in
  main) render MindLock_Main_Text ;;
  supp) render MindLock_Supplementary ;;
  mp)   render MindLock_MP ;;
  # 'both' is the long-form pair and stays as it was, so existing habits and any
  # scripted callers keep working. 'all' adds the Molecular Psychiatry cut.
  both) render MindLock_Main_Text; render MindLock_Supplementary ;;
  all)  render MindLock_Main_Text; render MindLock_Supplementary; render MindLock_MP ;;
esac

# --publish pushes the built artifacts to the `docs-build` branch so the latest
# copies are always downloadable from GitHub. Notes on the design:
#
#   * docs-build is an ORPHAN branch, rebuilt from scratch and force-pushed every
#     time. .docx is a zip of XML, so git cannot delta-compress it and each build
#     would otherwise add ~8.5 MB of permanent history. A parentless commit that
#     replaces its predecessor keeps that flat.
#   * Built with plumbing (hash-object / mktree / commit-tree), NOT by checking
#     the branch out. Nothing touches your working tree, index, or HEAD, so this
#     is safe to run with uncommitted changes in progress.
#   * The .docx stay gitignored on main. Markdown remains the source of truth;
#     this branch is a distribution point, not a version history. Any past
#     version can be rebuilt from the corresponding main commit.
publish() {
  local branch="docs-build" src_commit tree commit stamp
  src_commit="$(git -C "$ROOT" rev-parse --short HEAD)"
  stamp="$(date -u '+%Y-%m-%d %H:%M UTC')"

  cat > "$D/.publish_readme" <<EOF
# MindLock — built documents

Latest rendered manuscript and supplement. **Do not edit anything here**: this
branch is regenerated and force-pushed by \`code/build_docs.sh --publish\`, so any
commit made to it is discarded on the next build.

Built:            $stamp
From main commit: $src_commit

The Markdown in \`repo/Docs/\` on \`main\` is the source of truth. To reproduce an
older version, check out that commit and run \`bash code/build_docs.sh\`.
EOF

  local entries="" f name blob
  # MindLock_MP.* is the Molecular Psychiatry cut. It is listed here because --publish
  # previously carried only the long-form pair, so the MP draft was committed and
  # buildable but absent from the branch people actually download from.
  for f in "$D/MindLock_Main_Text.docx" "$D/MindLock_Supplementary.docx" "$D/MindLock_MP.docx" \
           "$D/MindLock_Main_Text.md" "$D/MindLock_Supplementary.md" "$D/MindLock_MP.md" \
           "$D/References_MP.md" \
           "$D/.publish_readme"; do
    [ -f "$f" ] || continue
    name="$(basename "$f")"
    [ "$name" = ".publish_readme" ] && name="README.md"
    blob="$(git -C "$ROOT" hash-object -w "$f")"
    entries+="100644 blob $blob	$name"$'\n'
  done
  rm -f "$D/.publish_readme"

  tree="$(printf '%s' "$entries" | git -C "$ROOT" mktree)"
  commit="$(git -C "$ROOT" commit-tree "$tree" \
              -m "Built docs from $src_commit ($stamp)")"
  git -C "$ROOT" update-ref "refs/heads/$branch" "$commit"
  git -C "$ROOT" push --force origin "$branch"

  local slug
  slug="$(git -C "$ROOT" remote get-url origin \
          | sed -E 's#\.git$##; s#.*[:/]([^/]+/[^/]+)$#\1#')"
  echo
  echo "== published to branch '$branch' (built from $src_commit)"
  echo "   https://github.com/$slug/raw/$branch/MindLock_MP.docx            <- Molecular Psychiatry cut"
  echo "   https://github.com/$slug/raw/$branch/MindLock_Supplementary.docx"
  echo "   https://github.com/$slug/raw/$branch/MindLock_Main_Text.docx      <- long form"
}

[ "$publish" -eq 1 ] && publish
exit 0
