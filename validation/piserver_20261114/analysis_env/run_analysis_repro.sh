#!/usr/bin/env bash
# Rerun the committed sulfa-nlo analyses with the recorded commands, writing only into OUT.
# usage: run_analysis_repro.sh REPO OUT PYTHON
# The repo is only read (PYTHONDONTWRITEBYTECODE=1; --json and stdout go to OUT; expedge_rows.py runs in a copy).
set -u
REPO=$1; OUT=$2; PY=$3
export PYTHONDONTWRITEBYTECODE=1 TMPDIR=$OUT/tmp
mkdir -p "$OUT/tmp"
cd "$REPO" || exit 1
log() { echo "$(date -Is) $*" >> "$OUT/run.log"; }
run() {  # run NAME CMD...  (stdout -> OUT/NAME.stdout, stderr -> OUT/NAME.stderr)
  local name=$1; shift
  local t0=$(date +%s.%N)
  "$@" > "$OUT/$name.stdout" 2> "$OUT/$name.stderr"; local rc=$?
  log "$name rc=$rc $(echo "$(date +%s.%N) - $t0" | bc) s :: $*"
}
md5sum results/summary.csv > "$OUT/summary_csv_md5_before.txt"
log "start host=$(hostname) python=$PY $($PY -V 2>&1) repo=$REPO"

# 1-2. KDP experimental-edge (D5) analyses: results/stage3/<ID>/expedge/optic_expedge_analysis.{txt,json}
for id in KDP_a_Fdd2 KDP_c_midH; do
  mkdir -p "$OUT/$id/expedge"
  run "$id/expedge/optic_expedge_analysis" "$PY" scripts/optic_analysis.py results/stage3/$id/expedge/optic_expedge.in \
      --system-info systems/$id/system_info.json --json "$OUT/$id/expedge/optic_expedge_analysis.json"
  mv "$OUT/$id/expedge/optic_expedge_analysis.stdout" "$OUT/$id/expedge/optic_expedge_analysis.txt"
done

# 3. one production optic set: KDP_a_Fdd2 production (PBE, HSE scissor, HSE +-0.3 eV)
mkdir -p "$OUT/KDP_a_Fdd2/production"
for v in optic_pbe optic_hse optic_hse_plus300meV optic_hse_minus300meV; do
  run "KDP_a_Fdd2/production/${v}_analysis" "$PY" scripts/optic_analysis.py results/stage3/KDP_a_Fdd2/production/$v.in \
      --system-info systems/KDP_a_Fdd2/system_info.json --json "$OUT/KDP_a_Fdd2/production/${v}_analysis.json"
  mv "$OUT/KDP_a_Fdd2/production/${v}_analysis.stdout" "$OUT/KDP_a_Fdd2/production/${v}_analysis.txt"
done

# 4. a --compare run: KDP_c band series nb16 (results/conv/nb16/KDP_c_midH/compare_bands.json; system_info found upward)
mkdir -p "$OUT/conv/nb16/KDP_c_midH"
P=results/conv/nb16/KDP_c_midH
run "conv/nb16/KDP_c_midH/compare_bands" "$PY" scripts/optic_analysis.py --compare $P/optic_pbe_nbs96.in $P/optic_pbe_nbs160.in \
    $P/optic_pbe_nbs240.in $P/optic_pbe_nbs320.in $P/optic_pbe_nbs440.in $P/optic_pbe_nbs560.in $P/optic_pbe.in \
    --series bands --json "$OUT/conv/nb16/KDP_c_midH/compare_bands.json"

# 5. scripts/expedge_rows.py COMMIT (no dry-run mode: it appends to ./results/summary.csv, so it runs in a copy whose
#    summary.csv is the committed file without its 10 expedge rows; it reads the analysis JSON made in step 1-2)
E=$OUT/expedge_rows_cwd
for id in KDP_a_Fdd2 KDP_c_midH; do
  mkdir -p "$E/results/stage3/$id/expedge"
  cp -p results/stage3/$id/expedge/scissor_expedge.json results/stage3/$id/expedge/optic_expedge_*-ChiTotRe.out \
     "$E/results/stage3/$id/expedge/"
  cp -p "$OUT/$id/expedge/optic_expedge_analysis.json" "$E/results/stage3/$id/expedge/"
done
head -n 120 results/summary.csv > "$E/results/summary.csv"
( cd "$E" && run expedge_rows "$PY" "$REPO/scripts/expedge_rows.py" 9a973a6 )

# 6. unit tests (command from the test's docstring) and the optics_tools self-test
run test_optic_analysis "$PY" -I scripts/tests/test_optic_analysis.py -v
run optics_tools_selftest "$PY" scripts/optics_tools.py selftest

md5sum results/summary.csv > "$OUT/summary_csv_md5_after.txt"
log "end"
