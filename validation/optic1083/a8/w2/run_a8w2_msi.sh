#!/usr/bin/env bash
# SA_ClO4 A8 wave 2 analysis on msi (A9), in the work copy W made by stage_a8w2_msi.sh (repo subset + raw/a8 + ref/w1),
# as validation/optic1083/a8/scripts/run_a8w1_msi.sh did for wave 1: one core, nice 10, one BLAS thread, vmem cap 3 GB
# (msi's other processes are ph.x / the V4R chain). Each step: stdout -> out/<name>.txt, stderr + wall/peak RSS ->
# out/<name>.log. Wave 1 took < 1 s and < 52 MB per step.
#  0. md5 of the work copy: REPO_FILES.md5 and raw/a8/MD5SUMS.w2 (STOP on any mismatch)
#  1. NaN gate (tools/optic_nan_check.py e0d17c33, --require-nc: msi's py env has h5py, so every OPTIC.nc is read) on
#     each raw root BEFORE anything reads it (NAN_GATE.md rule; check_rerun.py's max() verdicts can hide a NaN). STOP on
#     anything but PASS.
#  2. merge the 4 wave-2 roots (merge_a8.py 4148f7e8; SUBMIT_D2 §5 step 9: drop _shg<ijk>/_lin<ij>)
#  3. per-job checks (plan §3, RERUN_CHECKS.md): check_rerun.py (317c0a9b) for each of the 32 SHG jobs, static
#     (R+AR) - 2R and the consistency items. R vs archive and linopt vs archive are N/A for every wave-2 leg: the only
#     archived 10.0.3 SA_ClO4 production (r1_c3rit_final: optic_hse, optic_pbe, optic_hse_{plus,minus}300meV) is at
#     nband_sum 1012, and the ±300 meV ones use the US scissors (0.0549813967 / 0.0329318033 Ha, not the NC
#     0.0550542 / 0.0330046 Ha of A8); there is no 10.0.3 nbs1518 or nbs2024 run (A runbook §3)
#  4. static_root.py (a66db2e3): the whole-root (R+AR) - 2R verdict (largest-component normalisation; decides, as W1)
#  5. optic_analysis.py (f0726aba; it gates each root itself and needs tools/optic_nan_check.py beside scripts/) on the
#     4 merged roots, nb22 system_info.json and gs.abi
#  6. scan_doubling.py (4f3c5144) over hse 1012 (wave 1) / 1518 (wave 2) / 2024 (wave 1), pairs 1012:1518, 1518:2024 and
#     1012:2024 (information; the 1012:2024 step must reproduce W1_RESULT.md: +19.15 % at 1064 nm)
#  7. trend_1518.py: 1518 inside [min, max] of 1012 and 2024 for every reported quantity; trigger = max|d| at static,
#     1550, 1064 nm (DECISION_SHG_REPORTING.md)
#  8. a9_rows.py: CANDIDATE summary.csv rows (out/a9_rows_candidate.csv); results/summary.csv is not touched here
# Environment overrides (used by the Pi test on wave-1 data, validation/optic1083/a8/w2/tests/test_run_w1.sh):
#   W, PY (analysis: numpy + spglib), PY_H5 (gate + check_rerun: numpy + h5py; default PY), A8W2_ROOTS, J1012, J1518,
#   J2024, A8W2_RAW_MD5 (default MD5SUMS.w2), A8W2_SKIP_MD5=1, A8W2_NO_ULIMIT=1, A8W2_SKIP_ROWS=1 (test only: wave-1 roots have no pbe/±300 meV)
set -euo pipefail
W=${W:-/data/runs/validation/optic1083/reruns/analysis_SA_ClO4_a8w2}
PY=${PY:-/data/miniforge3/envs/py/bin/python}
PY_H5=${PY_H5:-$PY}
S=validation/optic1083/a8/scripts
S2=validation/optic1083/a8/w2
RR=validation/optic1083/reruns
RAW=raw/a8
D=results/stage3/SA_ClO4/a8_ar1083
O=$W/out
ROOTS=${A8W2_ROOTS:-"optic_hse_nbs1518 optic_pbe_nbs2024 optic_hse_plus300meV_nbs2024 optic_hse_minus300meV_nbs2024"}
J1012=${J1012:-ref/w1/optic_hse_nbs1012_analysis.json}
J2024=${J2024:-ref/w1/optic_hse_nbs2024_analysis.json}
J1518=${J1518:-$D/optic_hse_nbs1518_analysis.json}
RAW_MD5=${A8W2_RAW_MD5:-MD5SUMS.w2}
cd "$W"
if [ -e "$O/DONE" ] || [ -e "$O/STOPPED" ]; then echo "STOP: $O already holds a run (DONE/STOPPED); use a new W"; exit 2; fi
mkdir -p "$O/checks" "$O/gate" "$D"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CHECK_RERUN_DIR=$W/$RR
[ "${A8W2_NO_ULIMIT:-0}" = 1 ] || ulimit -v 3000000
stop() { echo "STOP: $*" | tee "$O/STOPPED"; exit 3; }
run() {     # run NAME INTERPRETER SCRIPT ARGS...
  local name=$1 py=$2; shift 2
  echo "== $name: $(date -u +%FT%TZ) on $(hostname)" > "$O/$name.log"
  /usr/bin/time -f "wall %e s, maxRSS %M kB, exit %x" -a -o "$O/$name.log" nice -n 10 "$py" -I "$@" > "$O/$name.txt" 2>> "$O/$name.log"
}
SHG8="112 123 211 213 222 233 312 323"
declare -A LINOF=([112]=22 [123]=11 [211]=33 [213]=12 [222]=23 [233]=13 [312]= [323]=)
jobstem() { local r=$1 c=$2; [ -n "${LINOF[$c]}" ] && echo "${r}_shg${c}_lin${LINOF[$c]}" || echo "${r}_shg${c}"; }
echo "run_a8w2_msi.sh start $(date -u +%FT%TZ) on $(hostname); W=$W; roots: $ROOTS" | tee "$O/run.txt"
# 0. work-copy md5
if [ "${A8W2_SKIP_MD5:-0}" != 1 ]; then
  md5sum -c --quiet REPO_FILES.md5 || stop "REPO_FILES.md5 mismatch in $W"
  (cd $RAW && md5sum -c --quiet $RAW_MD5) || stop "raw/a8/$RAW_MD5 mismatch in $W"
  echo "0. md5 OK: REPO_FILES.md5 $(wc -l < REPO_FILES.md5) files, $RAW_MD5 $(wc -l < $RAW/$RAW_MD5) files" | tee -a "$O/run.txt"
fi
# 1. NaN gate on the raw roots (before merge_a8.py and check_rerun.py read them)
for r in $ROOTS; do
  run gate/raw_$r "$PY_H5" tools/optic_nan_check.py $RAW/$r --require-nc --json $O/gate/raw_$r.json \
    || stop "NaN gate on $RAW/$r: $(tail -1 $O/gate/raw_$r.txt) (exit $(tail -1 $O/gate/raw_$r.log))"
  echo "1. gate $r: $(tail -1 $O/gate/raw_$r.txt)" | tee -a "$O/run.txt"
done
# 2. merge
for r in $ROOTS; do
  run merge_$r "$PY" $S/merge_a8.py stage_d2/a8/lanes.tsv $RAW/$r $r $D || stop "merge $r: $(tail -1 $O/merge_$r.txt)"
  echo "2. $(tail -1 $O/merge_$r.txt)" | tee -a "$O/run.txt"
done
# 3. per-job checks (no archive counterpart for any wave-2 leg: R vs archive and linopt vs archive N/A)
for r in $ROOTS; do
  for c in $SHG8; do
    st=$(jobstem $r $c)
    run checks/rerun_$st "$PY_H5" $RR/check_rerun.py --label A8W2_SA_ClO4_$st --run-dir $RAW/$r --stem $st \
        --out $O/checks/rerun_$st.json || stop "check_rerun $st"
    echo "3. $(head -1 $O/checks/rerun_$st.txt)" >> "$O/run.txt"
  done
done
# 4. whole-root static check (decides, as wave 1)
run static_root "$PY" $S/static_root.py $O/checks $ROOTS --json $O/static_root.json || stop "static_root"
sed 's/^/4. /' $O/static_root.txt | tee -a "$O/run.txt"
# 5. optic_analysis.py (f0726aba) on the merged roots (inputs differ only in the component lines: merge_a8.py checked it)
for r in $ROOTS; do
  logs=(); for c in $SHG8; do logs+=($D/$(jobstem $r $c).log); done
  run ${r}_analysis "$PY" scripts/optic_analysis.py $D --root $r --optic-input $D/$(jobstem $r 112).in \
      --optic-log "${logs[@]}" --system-info stage_a/nb22/SA_ClO4/system_info.json \
      --structure-abi stage_a/nb22/SA_ClO4/03_abinit_optics/gs.abi --json $D/${r}_analysis.json \
      || stop "optic_analysis $r: $(tail -2 $O/${r}_analysis.log | head -1)"
  cp $O/${r}_analysis.txt $D/${r}_analysis.txt
  echo "5. $r: $(grep -m1 'max |d|' $O/${r}_analysis.txt | sed 's/^ *//'); $(grep -m1 'Delta n' $O/${r}_analysis.txt | sed 's/^ *//')" | tee -a "$O/run.txt"
done
# 6. band steps over 1012 / 1518 / 2024 (information); scan_doubling.py reads optic_hse_nbs*_analysis.json of one dir
if [ -e "$J1518" ]; then
  mkdir -p $O/scan_dir
  cp "$J1012" $O/scan_dir/optic_hse_nbs1012_analysis.json
  cp "$J1518" $O/scan_dir/optic_hse_nbs1518_analysis.json
  cp "$J2024" $O/scan_dir/optic_hse_nbs2024_analysis.json
  run scan_steps "$PY" $RR/scan_doubling.py $O/scan_dir --pairs 1012:1518,1518:2024,1012:2024 \
      --json $O/scan_SA_ClO4_a8w2_steps.json || stop "scan_doubling"
  grep -A3 'step 1012 -> 2024' $O/scan_steps.txt | sed 's/^/6. /' | cut -c1-160 | tee -a "$O/run.txt"
  # 7. the 1518 trend (DECISION_SHG_REPORTING.md trigger)
  run trend_1518 "$PY" $S2/trend_1518.py --j1012 "$J1012" --j1518 "$J1518" --j2024 "$J2024" --json $O/trend_1518.json \
      || stop "trend_1518: $(tail -1 $O/trend_1518.txt)"
  grep -E '^(REPORT|TREND_1518)' $O/trend_1518.txt | sed 's/^/7. /' | tee -a "$O/run.txt"
else
  stop "no $J1518 (the hse nbs1518 analysis): trend not evaluated"
fi
# 8. candidate summary.csv rows (not appended anywhere)
if [ "${A8W2_SKIP_ROWS:-0}" != 1 ]; then
  # not fatal: a9_rows.py refuses rows when a check failed (consistency, whole-root static); the outputs above are still
  # fetched for inspection, and the refusal is in run.txt
  run a9_rows "$PY" $S2/a9_rows.py --dir $D --w1-dir ref/w1 --trend $O/trend_1518.json --static-root $O/static_root.json \
      --w1-static-root ref/w1/static_root.json --checks $O/checks --work-copy "msi:$W" --out $O/a9_rows_candidate.csv \
      || echo "8. NO CANDIDATE ROWS: $(tail -1 $O/a9_rows.txt)" | tee -a "$O/run.txt"
  [ -s $O/a9_rows_candidate.csv ] && echo "8. $(tail -1 $O/a9_rows.txt)" | tee -a "$O/run.txt"
fi
echo "ALL DONE $(date -u +%FT%TZ)" | tee "$O/DONE"
