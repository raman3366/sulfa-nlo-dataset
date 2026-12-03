#!/bin/bash
# Verifier of track figfix (3 Dec 2026): rerun the paper/figures pipeline twice in a mirror tree, so that nothing in
# the repository is written, and compare every output with the repository copy.
# The mirror links every top-level entry of the repo (read-only use) except paper/figures, which gets copies of the
# scripts, scripts/out/fig1_geometry.json (piserver step 1 output), candidate_rows.csv and TableS_kpath_labels.md.
# The two check JSONs that log absolute input paths (fig1, fig2) are compared after replacing the mirror root.
# Usage: bash reproduce_in_mirror.sh SCRATCH_DIR
set -euo pipefail
R=/root/workspace/R012_sulfa-nlo
S=${1:?scratch dir}
M=$S/figfix_mirror/R012_sulfa-nlo
mkdir -p "$M/paper/figures/scripts/out"
cd "$M"
for e in $(ls -A $R); do [ "$e" = paper ] || [ "$e" = .git ] || [ -e "$e" ] || ln -s "$R/$e" "$e"; done
for e in $(ls -A $R/paper); do [ "$e" = figures ] || [ -e "paper/$e" ] || ln -s "$R/paper/$e" "paper/$e"; done
cp -p $R/paper/figures/scripts/*.py paper/figures/scripts/
cp -p $R/paper/figures/scripts/out/fig1_geometry.json paper/figures/scripts/out/
cp -p $R/paper/figures/candidate_rows.csv $R/paper/figures/TableS_kpath_labels.md paper/figures/
export PYTHONDONTWRITEBYTECODE=1
list() { (cd "$1" && md5sum *.pdf *.png TRACE_*.md candidate_rows.csv TableS_kpath_labels.md scripts/out/*.json | sort -k2); }
for run in 1 2; do
  for s in fig1_packing fig2_bands_pdos fig3_linear fig4_shg fig5_localfields figS_si make_traces; do
    python3 paper/figures/scripts/$s.py > "$S/run${run}_$s.log" 2>&1 || { echo "FAIL $s (run $run)"; exit 1; }
  done
  python3 paper/figures/scripts/make_kpath_rows.py --check | tail -1
  list "$M/paper/figures" > "$S/run${run}_md5.txt"
done
cmp -s "$S/run1_md5.txt" "$S/run2_md5.txt" && echo "run 1 = run 2 ($(wc -l < $S/run1_md5.txt) files)" || echo "RUNS DIFFER"
# against the repository (path-normalised for fig1/fig2 check JSONs)
for f in fig1_check.json fig2_check.json; do
  sed "s#$M#$R#g" "$M/paper/figures/scripts/out/$f" > "$S/norm_$f"
  cp "$S/norm_$f" "$M/paper/figures/scripts/out/$f"
done
list "$M/paper/figures" > "$S/mirror_norm_md5.txt"
list "$R/paper/figures" > "$S/repo_md5.txt"
diff "$S/mirror_norm_md5.txt" "$S/repo_md5.txt" && echo "mirror = repository for all $(wc -l < $S/repo_md5.txt) outputs"
