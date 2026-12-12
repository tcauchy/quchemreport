#!/bin/bash
# PDF of the manual: build.sh manual.md [site-notes.md] -> manual.pdf next to it (OUT=... to change).
# site-notes.md (optional, kept outside the public repository) replaces the generic `site` boxes
# with the instructions of a laboratory (paths, cluster). Needs pandoc and a LaTeX installation.
set -e
here=$(cd "$(dirname "$0")" && pwd)
src=$1; notes=$2
out=${OUT:-${src%.md}.pdf}
args=(--from markdown --lua-filter "$here/site.lua" --include-in-header "$here/header.tex"
      -V geometry:margin=2cm -V colorlinks=true -V linkcolor=accent -V urlcolor=accent
      --highlight-style tango)
[ -n "$notes" ] && args+=(-M "site-notes=$notes")
cd "$(dirname "$src")"
pandoc "${args[@]}" "$(basename "$src")" -o "$out"
echo "$out"
