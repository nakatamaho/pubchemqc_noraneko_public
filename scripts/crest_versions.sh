#!/bin/bash
# Report the CREST and xtb versions and the CREST command line used in each
# kuroneko result tarball (Compound_*.<date>.<md5>.tar.gz). Only the first
# crest log and the first xtb log of each tarball are read.
#
# Usage: crest_versions.sh <dir with Compound_*.tar.gz> > crest_versions.tsv
# Output: tarball, CREST version line, xtb version line, CREST command line
for t in "$1"/Compound_*.tar.gz; do
  tmp=$(mktemp -d)
  tar -xzf "$t" -C "$tmp" --wildcards --occurrence=1 '*.gas.crest.log' 2>/dev/null
  tar -xzf "$t" -C "$tmp" --wildcards --occurrence=1 '*.gas.log' 2>/dev/null
  c=$(find "$tmp" -name '*.gas.crest.log' | head -1)
  x=$(find "$tmp" -name '*.gas.log' | head -1)
  cv=$(grep -a -m1 -E "Version [0-9]" "$c" 2>/dev/null | sed 's/^ *//')
  xv=$(grep -a -m1 -E "xtb version" "$x" 2>/dev/null | sed 's/^ *\* *//')
  cmd=$(grep -a -m1 -oE "crest [0-9]+\.xtbopt\.xyz .*" "$c" 2>/dev/null | sed 's/^crest [0-9]*/crest CID/')
  printf '%s\t%s\t%s\t%s\n' "$(basename "$t")" "$cv" "$xv" "$cmd"
  rm -rf "$tmp"
done
