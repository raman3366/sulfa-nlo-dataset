#!/usr/bin/env bash
# SA_ClO4 A8 wave 1 analysis on msi (25 Nov 2026), in the work copy W (repo mirror + raw/ + ref/), as
# validation/optic1083/h2c/scripts/run_h2c_msi.sh. One core, nice 10, one BLAS thread, vmem cap 3 GB (msi's other
# processes are ph.x jobs). Each step: stdout -> <name>.txt, stderr + wall/peak RSS -> <name>.log.
#  1. merge the 3 wave-1 roots (merge_a8.py; SUBMIT_D2 §5 step 9: drop _shg<ijk>/_lin<ij>)
#  2. per-job checks (plan §3, RERUN_CHECKS.md): check_rerun.py for each of the 24 SHG jobs; for optic_hseUS also
#     R vs the archived 10.0.3 production 1012 (G1.5 (i-a): requirement 1e-3 of the maximum; check_rerun's own limit
#     1e-6 is reported) and the linear part vs the archive (check_linear_job.py values; its "one lin, no nonlin"
#     consistency item is N/A by design for these combined jobs)
#  3. optic_analysis.py (564aafe4) on the 3 merged roots, nb22 system_info; 3b. frame cross-check with the
#     production system_info (tensors must be identical)
#  4. scan_doubling.py (4f3c5144) 1012:2024 = plan §7.2 (a) (max|d| < 5 % at static, 1550, 1064 nm)
#  5. cmp_p9.py = G1.5 (i-b) hse 1012 vs P9 with T2's limits
set -euo pipefail
W=/data/runs/validation/optic1083/reruns/analysis_SA_ClO4_a8
PY=/data/miniforge3/envs/py/bin/python
S=validation/optic1083/a8/scripts
RR=validation/optic1083/reruns
RAW=raw/a8
REF=ref/SA_ClO4_r1_c3rit_final
P9=/data/runs/validation/optic1083/reruns/scan_SA_ClO4_ar1083/results/stage3/SA_ClO4/production_ar1083
D=results/stage3/SA_ClO4/a8_ar1083
O=$W/out
cd "$W"
mkdir -p "$O/checks" "$O/repro_check" "$D"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CHECK_RERUN_DIR=$W/$RR
ulimit -v 3000000
run() {
  local name=$1; shift
  echo "== $name: $(date -u +%FT%TZ) on $(hostname)" > "$O/$name.log"
  /usr/bin/time -f "wall %e s, maxRSS %M kB, exit %x" -a -o "$O/$name.log" nice -n 10 "$PY" -I "$@" > "$O/$name.txt" 2>> "$O/$name.log"
  tail -1 "$O/$name.log"
}
ROOTS="optic_hse_nbs2024 optic_hse_nbs1012 optic_hseUS_nbs1012"
SHG8="112 123 211 213 222 233 312 323"
declare -A LINOF=([112]=22 [123]=11 [211]=33 [213]=12 [222]=23 [233]=13 [312]= [323]=)
jobstem() { local r=$1 c=$2; [ -n "${LINOF[$c]}" ] && echo "${r}_shg${c}_lin${LINOF[$c]}" || echo "${r}_shg${c}"; }
# 1. merge
for r in $ROOTS; do
  run merge_$r $S/merge_a8.py stage_d2/a8/lanes.tsv $RAW/$r $r $D
done
# 2. per-job checks
for r in $ROOTS; do
  for c in $SHG8; do
    st=$(jobstem $r $c)
    if [ "$r" = optic_hseUS_nbs1012 ]; then
      run checks/rerun_$st $RR/check_rerun.py --label A8W1_SA_ClO4_$st --run-dir $RAW/$r --stem $st \
          --archive-dir $REF --archive-stem optic_hse --out $O/checks/rerun_$st.json
      if [ -n "${LINOF[$c]}" ]; then
        run checks/linjob_$st $RR/check_linear_job.py --label A8W1_SA_ClO4_$st --run-dir $RAW/$r --stem $st \
            --archive-dir $REF --archive-stem optic_hse --out $O/checks/linjob_$st.json || true
      fi
    else
      run checks/rerun_$st $RR/check_rerun.py --label A8W1_SA_ClO4_$st --run-dir $RAW/$r --stem $st \
          --out $O/checks/rerun_$st.json
    fi
  done
done
# 3. optic_analysis.py on the merged roots (inputs differ only in the component lines: merge_a8.py checked it)
for r in $ROOTS; do
  logs=(); for c in $SHG8; do logs+=($D/$(jobstem $r $c).log); done
  run ${r}_analysis scripts/optic_analysis.py $D --root $r --optic-input $D/$(jobstem $r 112).in \
      --optic-log "${logs[@]}" --system-info stage_a/nb22/SA_ClO4/system_info.json \
      --structure-abi stage_a/nb22/SA_ClO4/03_abinit_optics/gs.abi --json $D/${r}_analysis.json
  cp $O/${r}_analysis.txt $D/${r}_analysis.txt
done
# 3b. frame/metadata cross-check: nbs1012 with the production system_info.json and gs.abi
r=optic_hse_nbs1012; logs=(); for c in $SHG8; do logs+=($D/$(jobstem $r $c).log); done
run repro_check/${r}_prodsysinfo scripts/optic_analysis.py $D --root $r --optic-input $D/$(jobstem $r 112).in \
    --optic-log "${logs[@]}" --system-info systems/SA_ClO4/system_info.json \
    --structure-abi systems/SA_ClO4/03_abinit_optics/gs.abi --json $O/repro_check/${r}_prodsysinfo.json
# 4. plan §7.2 (a): the doubling 1012 -> 2024 (hse, NC scissor)
run scan_doubling $RR/scan_doubling.py $D --pairs 1012:2024 --json $O/scan_SA_ClO4_a8_steps.json
# 5. G1.5 (i-b): hse 1012 vs P9
run cmp_p9 $S/cmp_p9.py --a8-dir $D --a8-root optic_hse_nbs1012 --a8-json $D/optic_hse_nbs1012_analysis.json \
    --p9-dir $P9 --p9-root optic_hse --p9-json $P9/optic_hse_analysis.json --json $O/cmp_p9.json
echo "ALL DONE $(date -u +%FT%TZ)" > $O/DONE
