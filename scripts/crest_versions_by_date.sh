#!/bin/bash
# Survey CREST/xtb versions and CREST options over time in the kuroneko results.
#
# Usage (run inside .../kuroneko/00done):
#   bash crest_versions_by_date.sh            # first and last tarball of each month
#   bash crest_versions_by_date.sh --all      # every tarball (slower)
#
# Writes crest_versions.tsv (one line per tarball read) and prints, for each
# combination of CREST version, xtb version and CREST command, the first and
# last date seen and the number of tarballs. Only the first crest log and the
# first xtb log in each tarball are read.

set -u
MODE=${1:-sample}
LIST=$(mktemp)
OUT=crest_versions.tsv

# date (YYYYMMDD) <TAB> path, sorted by date
find . -mindepth 2 -maxdepth 2 -name 'Compound_*.tar.gz' \
  | sed -E 's|^(.*\.([0-9]{8})\.[0-9a-f]{32}\.tar\.gz)$|\2\t\1|' \
  | sort > "$LIST"

echo "tarballs: $(wc -l < "$LIST")"
echo "tarballs per month:"
cut -c1-6 "$LIST" | uniq -c

if [ "$MODE" = "--all" ]; then
  PICK=$(cut -f2 "$LIST")
else
  # first and last tarball of each month
  PICK=$(awk -F'\t' '{m=substr($1,1,6); if(!(m in first)){first[m]=$2; order[++n]=m}; last[m]=$2}
                     END{for(i=1;i<=n;i++){print first[order[i]]; if(last[order[i]]!=first[order[i]]) print last[order[i]]}}' "$LIST")
fi

: > "$OUT"
for t in $PICK; do
  d=$(echo "$t" | sed -E 's/.*\.([0-9]{8})\.[0-9a-f]{32}\.tar\.gz$/\1/')
  tmp=$(mktemp -d)
  tar -xzf "$t" -C "$tmp" --wildcards --occurrence=1 '*.gas.crest.log' 2>/dev/null
  tar -xzf "$t" -C "$tmp" --wildcards --occurrence=1 '*.gas.log' 2>/dev/null
  c=$(find "$tmp" -name '*.gas.crest.log' | head -1)
  x=$(find "$tmp" -name '*.gas.log' | head -1)
  cv=$(grep -a -m1 -E "Version [0-9]" "$c" 2>/dev/null | sed -E 's/^ *Version ([^,]*),.*/\1/')
  xv=$(grep -a -m1 -E "xtb version" "$x" 2>/dev/null | sed -E 's/^.*xtb version ([^ ]*).*compiled by .([^ ]*). on ([^ ]*).*/\1 (\2, \3)/')
  cmd=$(grep -a -m1 -oE "crest [0-9]+\.xtbopt\.xyz .*" "$c" 2>/dev/null | sed -E 's/^crest [0-9]+\.xtbopt\.xyz //')
  printf '%s\t%s\tCREST %s\txtb %s\t%s\n' "$d" "$(basename "$t")" "${cv:-?}" "${xv:-?}" "${cmd:-?}" | tee -a "$OUT"
  rm -rf "$tmp"
done
rm -f "$LIST"

echo
echo "first date / last date / tarballs / CREST / xtb / options:"
awk -F'\t' '{k=$3"\t"$4"\t"$5; if(!(k in a)||$1<a[k])a[k]=$1; if($1>b[k])b[k]=$1; n[k]++}
            END{for(k in a) print a[k]"\t"b[k]"\t"n[k]"\t"k}' "$OUT" | sort
