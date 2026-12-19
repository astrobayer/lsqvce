#!/bin/sh
# Build lsqvce_theory.pdf -- the mathematical framework of lsqvce -- from the
# LaTeX source in this folder (pdflatex, three passes: the contents and the
# cross-references settle). Run from anywhere; writes the PDF into the toolbox root.
# Created 2026-10-12 (CEST, UTC+02:00) with assistance from Claude (Anthropic),
# model Claude Opus 5.5 -- WP-124.
set -e
cd "$(dirname "$0")"
# Reproducible bytes (WP-207): pdflatex takes SOURCE_DATE_EPOCH for the creation
# and modification dates and, with FORCE_SOURCE_DATE=1, for the file identifier,
# which it derives from the date and the job name (main). The date is that of
# +lsqvce/Contents.m ("% Version X.Y.Z  dd-Mmm-yyyy"), UTC midnight; a caller's wins.
if [ -z "${SOURCE_DATE_EPOCH:-}" ]; then
  d=$(sed -n 's/^%[[:space:]]*Version[[:space:]]*[^[:space:]]*[[:space:]]*\([0-9]\{1,2\}-[A-Za-z]\{3\}-[0-9]\{4\}\).*/\1/p' ../../../+lsqvce/Contents.m | head -1)
  SOURCE_DATE_EPOCH=$(date -u -d "$d" +%s)
fi
export SOURCE_DATE_EPOCH FORCE_SOURCE_DATE=1
pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null
pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null
pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null
mv main.pdf ../../lsqvce_theory.pdf
rm -f main.aux main.log main.out main.toc
echo "built lsqvce_theory.pdf"
