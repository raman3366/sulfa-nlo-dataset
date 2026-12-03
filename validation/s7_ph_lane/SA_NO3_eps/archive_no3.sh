#!/bin/bash
# archive_no3.sh SNAPSHOT_DIR LOCAL_DIR -- SA_NO3 QE ph.x eps_inf set (full, lrpa, lnoloc; s7, 20 Nov 2026).
# s7 is stopped for the project hold, so the files come from its hold snapshot on the Pi (tools/hold_snapshot.sh:
# SNAPSHOT_OK s7 655 files f2a8c6bc, MD5SUMS == MD5SUMS.vm, i.e. md5 computed on s7), not from the VM.
# The layout of pull_clo4.sh (SA_ClO4 full-run archive 04_phonons_20261120) is kept:
#   runs/SA_NO3/04_phonons/X -> X ; runs/phE_probe/SA_NO3/X -> _phE_probe/X ; queue/SA_NO3-ph_*/X -> _queue/SA_NO3-ph_*/X
# Copies with cp -p (no clobber); LOCAL_DIR must be new or empty. Writes LOCAL_DIR/MD5SUMS (md5 of the copies) and
# LOCAL_DIR/MD5SUMS.snapshot (the snapshot's own MD5SUMS lines for the same files, paths mapped as above) and prints
# "MD5 MATCH <n> files <md5 of MD5SUMS>" only if the two are identical. No deletions anywhere (no rm -rf).
set -euo pipefail
SNAP=$1; LD=$2
if [ -d "$LD" ] && [ -n "$(ls -A "$LD")" ]; then echo "LOCAL_DIR $LD is not empty"; exit 2; fi
cmp -s "$SNAP/MD5SUMS" "$SNAP/MD5SUMS.vm" || { echo "snapshot MD5SUMS != MD5SUMS.vm"; exit 3; }
mkdir -p "$LD"
W=$(mktemp -d)
# snapshot MD5SUMS lines: '<md5>  <path relative to /data>'
awk 'substr($0,35) ~ /^runs\/SA_NO3\/04_phonons\// {print}' "$SNAP/MD5SUMS" > "$W/a"
awk 'substr($0,35) ~ /^runs\/phE_probe\/SA_NO3\// {print}' "$SNAP/MD5SUMS" > "$W/b"
awk 'substr($0,35) ~ /^queue\/SA_NO3-ph_/ {print}' "$SNAP/MD5SUMS" > "$W/c"
for g in a b c; do [ "$(wc -l < "$W/$g")" -gt 0 ] || { echo "empty group $g"; exit 4; }; done
: > "$W/map"
sed -E 's#^(.{32})  runs/SA_NO3/04_phonons/(.*)$#\1  runs/SA_NO3/04_phonons/\2\t\2#' "$W/a" >> "$W/map"
sed -E 's#^(.{32})  runs/phE_probe/SA_NO3/(.*)$#\1  runs/phE_probe/SA_NO3/\2\t_phE_probe/\2#' "$W/b" >> "$W/map"
sed -E 's#^(.{32})  queue/(.*)$#\1  queue/\2\t_queue/\2#' "$W/c" >> "$W/map"
: > "$LD/MD5SUMS.snapshot"
while IFS=$'\t' read -r line dst; do
  src=${line:34}; sum=${line:0:32}
  mkdir -p "$LD/$(dirname "$dst")"
  cp -p --no-clobber "$SNAP/$src" "$LD/$dst"
  printf '%s  %s\n' "$sum" "$dst" >> "$LD/MD5SUMS.snapshot"
done < "$W/map"
cut -c35- "$LD/MD5SUMS.snapshot" > "$W/all"
(cd "$LD" && xargs -d '\n' md5sum < "$W/all" > MD5SUMS)
rm -f "$W/a" "$W/b" "$W/c" "$W/map" "$W/all"; rmdir "$W"
if cmp -s "$LD/MD5SUMS" "$LD/MD5SUMS.snapshot"; then
  echo "MD5 MATCH $(wc -l < "$LD/MD5SUMS") files $(md5sum "$LD/MD5SUMS" | cut -c1-8)"
else
  echo "MD5 MISMATCH"; diff "$LD/MD5SUMS" "$LD/MD5SUMS.snapshot" | head; exit 5
fi
